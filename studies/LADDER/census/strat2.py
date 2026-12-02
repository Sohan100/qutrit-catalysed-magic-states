"""Second-order yield coefficient from two-fault shots (engine strat mode, k = 2).

    python3 strat2.py <name> <noise> [--shots N] [--seed S]

To second order, with o_l = r_l/(1-r_l), rho_l = mean rejection of location l alone and a_f the census acceptance of
fault f:
    -ln Y = sum_l r_l rho_l + (1/2) sum_l (r_l rho_l)^2 + sum_{l<l'} o_l o_l' E[a_f a_f' - A_ff'] + O(p^3)
where A_ff' is the acceptance of the two faults together. strat k=2 draws the location pair with probability
o_l o_l' / Lambda_2 and uniform Paulis, so C = [ (1/2) sum (r rho)^2 + Lambda_2 E_strat(a a' - A) ] / p^2 with
Lambda_2 = sum_{l<l'} o_l o_l'. a_f comes from census/res/<name>_<noise>.faults.npz. Acceptance is the production
rule (abort=1 runs, SoftAnalyzer tl2s load). Writes census/res/<name>_<noise>.strat2.json.
"""
import json, math, os, subprocess, sys, time
from collections import defaultdict
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from census import Census, NP, ROLES, STAGES, REASONS, CEN, ENG, role_weights, pauli, NL  # noqa: E402

BATCH = 40000


def main():
    a = sys.argv[1:]
    shots, seed = 1000000, 7
    if '--shots' in a:
        i = a.index('--shots'); shots = int(a[i + 1]); del a[i:i + 2]
    if '--seed' in a:
        i = a.index('--seed'); seed = int(a[i + 1]); del a[i:i + 2]
    name, noise = a
    t0 = time.time()
    C = Census(name, noise)
    p = C.p
    fz = np.load('%s/res/%s.faults.npz' % (CEN, C.tag))
    accp = {}
    for l, k, n, s in zip(fz['loc'], fz['k'], fz['nrej'], fz['S']):
        accp[(int(l), int(k))] = 1 - n / s
    # Pauli exponents -> k per op
    kof = {op: {tuple(pauli(op, k)): k for k in range(NP[op])} for op in NP}
    rates = np.array([r for op, r, tg, t in C.locs])
    o = rates / (1 - rates)
    lam2 = 0.5 * (o.sum() ** 2 - (o ** 2).sum())
    lam2c = 0.5 * ((rates / p).sum() ** 2 - ((rates / p) ** 2).sum())      # p^2 coefficient
    rho = np.zeros(len(C.locs))
    for (l, k), av in accp.items():
        rho[l] += (1 - av) / NP[C.locs[l][0]]
    self_term = 0.5 * float(np.sum((rates / p * rho) ** 2))
    # fault label: role with the largest credit, and stage
    def label(l, k):
        w = role_weights(C.locs[l][0], k, C.qroles[l])
        return ROLES[int(np.argmax(w))]
    out = '%s/tmp/%s.strat2.jsonl' % (CEN, C.tag)
    cmd = [ENG, C.pir, 'strat', 'k=2', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'outall=1', 'logf=1',
           'out=' + out]
    r = subprocess.run(cmd, capture_output=True, text=True, check=True)
    agg = json.loads(r.stdout.replace(NL, " "))
    t1 = time.time()
    X = []
    lab = []
    rea = []
    lines, rows = [], []

    def flush():
        good = [i for i, d in enumerate(rows) if d.get('st') in ('accepted', 'completed') and 'fin' in d]
        tmp = '%s/tmp/%s.s2batch.jsonl' % (CEN, C.tag)
        with open(tmp, 'w') as fh:
            for i in good:
                fh.write(lines[i] + NL)
        ok = np.zeros(len(rows), dtype=bool)
        code = np.full(len(rows), 4)       # aborted or unsupported: rejected (aborts are PS by construction)
        for i, d in enumerate(rows):
            if d.get('st') == 'aborted':
                code[i] = 0
        if good:
            sh = C.A.load(tmp)
            D = sh['D']
            ps = D[:, C.ps].any(axis=1)
            tl = C.A.cser.accept_matrix2(D)
            lamv, syn0 = C.A.catfinal.decode([rows[i]['fin'] for i in good], correct=False)
            cc = np.full(len(good), -1)
            cc[lamv != 1] = 3; cc[~syn0] = 2; cc[~tl] = 1; cc[ps] = 0
            for j, i in enumerate(good):
                ok[i] = sh['ok'][j]
                code[i] = cc[j]
        for i, d in enumerate(rows):
            fl = d['fl']
            assert len(fl) == 2
            fs = []
            for f in fl:
                l = f[0]
                op = C.locs[l][0]
                pp = tuple(f[1:5]) if op in ('QDEP2', 'TDEP2', 'HDEP2') else (f[1], f[2], 0, 0)
                fs.append((l, kof[op][pp]))
            aa = accp[fs[0]] * accp[fs[1]]
            X.append(aa - float(ok[i]))
            lab.append(tuple(sorted((label(*fs[0]), label(*fs[1])))) + tuple(sorted((C.stage[fs[0][0]], C.stage[fs[1][0]]))))
            rea.append(int(code[i]))
        lines.clear(); rows.clear()

    with open(out) as fh:
        for line in fh:
            s = line.rstrip(NL)
            lines.append(s)
            rows.append(json.loads(s))
            if len(lines) >= BATCH:
                flush()
    flush()
    os.remove(out)
    X = np.array(X)
    n = len(X)
    assert n == agg['agg']['shots'], (n, agg['agg']['shots'])
    EX, sEX = float(X.mean()), float(X.std(ddof=1) / math.sqrt(n))
    Cpair = lam2c * EX
    Cerr = lam2c * sEX
    # mechanisms: contributions to C by (role pair, stage pair) and by rejection reason, for new rejections (X > 0)
    # and rescues (X < 0)
    by_lab = defaultdict(float)
    by_rea = defaultdict(float)
    for x, lb, rc in zip(X, lab, rea):
        if x != 0:
            by_lab['%s+%s | %s+%s' % lb] += lam2c * x / n
            by_rea[REASONS[rc] if rc >= 0 else 'accepted'] += lam2c * x / n
    top = sorted(by_lab.items(), key=lambda kv: -abs(kv[1]))[:15]
    res = dict(name=name, noise=noise, shots=n, seed=seed, Lambda2_coef=lam2c, Lambda2_at_p=lam2, E_X=EX, E_X_err=sEX,
               C_pairs=Cpair, C_pairs_err=Cerr, C_self=self_term, C=Cpair + self_term, C_err=Cerr,
               n_new_reject=int((X > 0.5).sum()), n_rescue=int((X < -0.5).sum()), n_fractional=int(((X != 0) & (np.abs(X) < 0.5)).sum()),
               by_reason=dict(by_rea), top_mechanisms=top, engine_counts=agg['agg']['counts'],
               engine_seconds=t1 - t0, seconds=time.time() - t0)
    json.dump(res, open('%s/res/%s.strat2.json' % (CEN, C.tag), 'w'), indent=1)
    print('%s %s: %d shots, E[X] %.3g +- %.2g, C = %.0f (pairs %.0f +- %.0f, self %.0f), %.0fs' % (
        name, noise, n, EX, sEX, Cpair + self_term, Cpair, Cerr, self_term, time.time() - t0), flush=True)
    for k, v in top[:8]:
        print('   %8.0f  %s' % (v, k))
    print('   by reason', {k: round(v) for k, v in by_rea.items()})


if __name__ == '__main__':
    main()
