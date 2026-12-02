"""Stratified yield: Y(p) = prod_l (1 - r_l) sum_k e_k(o) A_k, with A_k the production acceptance of shots with
exactly k faults (engine strat mode, abort=1) and e_k the elementary symmetric polynomials of the odds o_l = r_l/(1-r_l).
No expansion in p, so it checks the strat machinery against the measured yield and shows how large the terms beyond
B p are.

    python3 stratk.py <name> <noise> --kmax K --shots N [--p 0.0005,0.001,0.002]

The circuit at p = 1e-3 fixes the location set. Rates at another p are r_l * p / 1e-3 (all ladder circuits scale
linearly with p; checked for SD6 by diffing the PIRs). Writes census/res/<name>_<noise>.stratk.json.
"""
import json, math, os, subprocess, sys, time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from census import Census, CEN, ENG, NL  # noqa: E402

BATCH = 40000


def acceptance(C, k, shots, seed):
    out = '%s/tmp/%s.stratk.jsonl' % (CEN, C.tag)
    cmd = [ENG, C.pir, 'strat', 'k=%d' % k, 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + out]
    r = subprocess.run(cmd, capture_output=True, text=True, check=True)
    agg = json.loads(r.stdout.replace(NL, ' '))['agg']
    n_ok = 0
    lines = []

    def flush():
        nonlocal n_ok
        if not lines:
            return
        tmp = '%s/tmp/%s.skbatch.jsonl' % (CEN, C.tag)
        with open(tmp, 'w') as fh:
            for s in lines:
                fh.write(s + NL)
        sh = C.A.load(tmp)
        n_ok += int(sh['ok'].sum())
        lines.clear()

    with open(out) as fh:
        for line in fh:
            lines.append(line.rstrip(NL))
            if len(lines) >= BATCH:
                flush()
    flush()
    os.remove(out)
    n = agg['shots']
    return n_ok / n, math.sqrt(max(n_ok, 1) * (n - n_ok) / n) / n, n, agg['counts']


def esym(o, K):
    e = np.zeros(K + 1)
    e[0] = 1.0
    for x in o:
        e[1:] += x * e[:-1].copy()
    return e


def main():
    a = sys.argv[1:]
    kmax, shots, ps = 20, 200000, [5e-4, 1e-3, 2e-3]
    if '--kmax' in a:
        i = a.index('--kmax'); kmax = int(a[i + 1]); del a[i:i + 2]
    if '--shots' in a:
        i = a.index('--shots'); shots = int(a[i + 1]); del a[i:i + 2]
    if '--p' in a:
        i = a.index('--p'); ps = [float(x) for x in a[i + 1].split(',')]; del a[i:i + 2]
    name, noise = a
    t0 = time.time()
    C = Census(name, noise)
    A = [1.0]
    sA = [0.0]
    info = []
    for k in range(1, kmax + 1):
        ak, sk, n, cnt = acceptance(C, k, shots, 5000 + k)
        A.append(ak); sA.append(sk)
        info.append(dict(k=k, A=ak, A_err=sk, shots=n, counts=cnt))
        print('k %2d  A %.5f +- %.5f  (%.0fs)' % (k, ak, sk, time.time() - t0), flush=True)
    A = np.array(A); sA = np.array(sA)
    r0 = np.array([l[1] for l in C.locs]) / C.p
    res = dict(name=name, noise=noise, kmax=kmax, shots_per_k=shots, A=info, Y={})
    fz = np.load('%s/res/%s.faults.npz' % (CEN, C.tag))
    B = float(np.sum(fz['rf'] / C.p * fz['nrej'] / fz['S']))
    for p in ps:
        r = r0 * p
        o = r / (1 - r)
        e = esym(o, kmax)
        w = np.exp(np.sum(np.log1p(-r))) * e            # P(exactly k faults)
        Y = float(np.sum(w * A))
        sY = float(math.sqrt(np.sum((w * sA) ** 2)))
        tail = float(1 - w.sum())                       # probability of more than kmax faults (not counted)
        res['Y']['%g' % p] = dict(Y=Y, Y_err=sY, tail_prob=tail, Y_first_order=math.exp(-B * p),
                                  C_eff=(-math.log(Y) - B * p) / p ** 2, C_eff_err=sY / Y / p ** 2)
        print('p %g: Y_strat %.5f +- %.5f (tail %.1e), exp(-Bp) %.5f, C_eff %.0f +- %.0f' % (
            p, Y, sY, tail, math.exp(-B * p), (-math.log(Y) - B * p) / p ** 2, sY / Y / p ** 2), flush=True)
    res['seconds'] = time.time() - t0
    json.dump(res, open('%s/res/%s.stratk.json' % (CEN, C.tag), 'w'), indent=1)


if __name__ == '__main__':
    main()
