"""Single-fault census of a ladder circuit: exact first-order yield coefficient B and single-fault safety.

    python3 census.py <name> <noise> [--samples S] [--refine R] [--p 0.001]

1. engine `single` mode (abort=0, dump=1): every main location x every Pauli of its channel, S shots each with
   different random ideal outcomes.
2. production acceptance on every shot: SoftAnalyzer(policy='tl2s', ...).load, i.e. no PS detector fired, the
   catalyst time-like rule accept_matrix2, zero final X-check syndrome, raw lambda = 1.
3. B = sum_f (r_f/p) Pr[f alone is rejected], r_f = location rate / number of Paulis of its channel. Faults whose
   acceptance differs between samples are rerun with R samples (--refine).
4. every accepted shot is decoded as t60t.py does (X sector LiftGap2, Z sector LiftGap2 with the catalyst transient
   extras). f1 of TransientExtras.fit is the first-order expectation of the production estimate (rate-weighted
   frequency of each catalyst deviation among accepted single faults), floored at 0.5/n with n = 1e5 x Y(p).
Writes census/res/<name>_<noise>.json, .faults.npz, .acc.jsonl.gz. Temporary dumps go to census/tmp.
"""
import gzip, json, math, os, re, subprocess, sys, time
import numpy as np

BASE = '@QCAT_ROOT@'
if not os.path.isdir(BASE):
    BASE = os.path.expanduser('~/LBL/handoff/qcat')
P = BASE + '/root/home/claude/work/protosim'
ENG = BASE + '/data/R12R_rtcorr/engine/protosim_r12'
CEN = BASE + '/data/LADDER/census'
os.chdir(P)
sys.path.insert(0, P)
from post.soft import SoftAnalyzer  # noqa: E402
from post.liftgap import LiftGap2  # noqa: E402
from post.liftgap_t import TransientExtras, decode_with_extras, rows_for  # noqa: E402
from post.decoders import fidelity  # noqa: E402

NP = {'QDEP1': 3, 'QDEP2': 15, 'QXERR': 1, 'QZERR': 1, 'TDEP1': 8, 'TDEP2': 80, 'TXERR': 2, 'TZERR': 2, 'HDEP2': 35}
QUBIT_OPS = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR')
Q0 = {'SD6': 9e-5, 'SI1000': 1.4e-5}
ROLES = ['outer_data', 'outer_anc', 'column', 'copy', 'cc', 'cat_data', 'cat_anc']
STAGES = ['outer_prep', 'cat_prep', 'pass', 'final']
REASONS = ['ps', 'pass_rule', 'final_syn', 'lambda', 'unsupported']
FAILF = 1e-6
BATCH = 40000
NL = chr(10)


def pauli(op, k):
    """engine noise_pauli: k-th Pauli -> exponents p[4]"""
    q = k + 1
    p = [0, 0, 0, 0]
    if op == 'QDEP1': p[0] = q & 1; p[1] = q >> 1
    elif op == 'QDEP2': p = [q & 1, (q >> 1) & 1, (q >> 2) & 1, (q >> 3) & 1]
    elif op == 'QXERR': p[0] = 1
    elif op == 'QZERR': p[1] = 1
    elif op == 'TDEP1': p[0] = q % 3; p[1] = q // 3
    elif op == 'TDEP2': p = [q % 3, (q // 3) % 3, (q // 9) % 3, (q // 27) % 3]
    elif op == 'TXERR': p[0] = 1 + k
    elif op == 'TZERR': p[1] = 1 + k
    elif op == 'HDEP2': p = [(q % 4) & 1, (q % 4) >> 1, (q // 4) % 3, (q // 4) // 3]
    return p


def parse_locations(pir):
    """engine numbering: noise lines in file order, nt/arity locations each; tick = index of the enclosing TICK"""
    locs = []
    tick = -1
    branchq = []
    for line in open(pir):
        f = line.split()
        if not f:
            continue
        if f[0] == 'TICK':
            tick += 1
        elif f[0] == 'BRANCHQ':
            branchq.append(int(f[2]))
        elif f[0].startswith('OFFLINE'):
            raise RuntimeError('offline blocks are not handled')
        elif f[0] in NP:
            rate = float(f[1])
            tg = [int(x) for x in f[2:]]
            ar = 2 if f[0] in ('QDEP2', 'TDEP2', 'HDEP2') else 1
            for i in range(0, len(tg), ar):
                locs.append((f[0], rate, tuple(tg[i:i + ar]), tick))
    return locs, branchq


def classify(locs, branchq, meta, prot):
    qn, tn = meta['qubit_names'], meta['qutrit_names']
    col = set(branchq)
    qrole = []
    for i, n in enumerate(qn):
        if n.startswith('o_d'):
            qrole.append('column' if i in col else 'outer_data')
        elif n.startswith('o_z') or n.startswith('o_x'):
            qrole.append('outer_anc')
        elif re.fullmatch(r'p\d+_c\d+', n):
            qrole.append('copy')
        else:
            raise RuntimeError('unknown qubit name ' + n)
    trole = []
    for n in tn:
        if n.startswith('cat.d'):
            trole.append('cat_data')
        elif re.fullmatch(r'cat\.[ab][XZ]\d+', n):
            trole.append('cat_anc')
        else:
            raise RuntimeError('unknown qutrit name ' + n)
    ph = {x['name']: x for x in prot['phases']}
    to = meta['tick_orig']
    t_op, t_cp, t_fin = ph['outer_prep']['t1'], ph['catalyst_prep']['t1'], ph['final_check']['t0']
    stage = []
    qroles = []      # per location: role of each target
    for op, rate, tg, tick in locs:
        o = to[tick]
        if op == 'HDEP2':
            rr = ('cc', 'cc')
        elif op in QUBIT_OPS:
            rr = tuple(qrole[v] for v in tg)
        else:
            rr = tuple(trole[v] for v in tg)
        qroles.append(rr)
        if op == 'HDEP2' or 'copy' in rr:
            s = 'pass'
        elif o >= t_fin:
            s = 'final'
        elif op in QUBIT_OPS and o < t_op:
            s = 'outer_prep'
        elif op not in QUBIT_OPS and o < t_cp:
            s = 'cat_prep'
        else:
            s = 'pass'
        stage.append(s)
    return qroles, stage, dict(outer_prep_t1=t_op, cat_prep_t1=t_cp, final_t0=t_fin)


def role_weights(op, k, rr):
    """fraction of a fault credited to each role: by the qudits its Pauli acts on (half each for two)"""
    w = np.zeros(len(ROLES))
    if op == 'HDEP2':
        w[ROLES.index('cc')] = 1
        return w
    p = pauli(op, k)
    sup = [rr[0]] if len(rr) == 1 else [r for r, on in ((rr[0], p[0] or p[1]), (rr[1], p[2] or p[3])) if on]
    for r in sup:
        w[ROLES.index(r)] += 1.0 / len(sup)
    return w


class Census:
    def __init__(self, name, noise, p='0.001'):
        self.name, self.noise, self.p = name, noise, float(p)
        self.stem = '%s/data/LADDER/pir/%s/%s_%s_%s' % (BASE, name, name, noise, p)
        self.pir = self.stem + '.pir'
        self.meta = json.load(open(self.stem + '.meta.json'))
        self.prot = json.load(open(self.stem + '.protocol.json'))
        self.locs, self.branchq = parse_locations(self.pir)
        assert len(self.locs) == self.meta['nloc'], (len(self.locs), self.meta['nloc'])
        self.qroles, self.stage, self.bounds = classify(self.locs, self.branchq, self.meta, self.prot)
        self.q = float('%.3g' % (Q0[noise] * self.p / 1e-3))
        t0 = time.time()
        self.A = SoftAnalyzer(self.pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=self.q,
                              rej_mode='mark')
        assert self.A.qrule is None
        self.ps = np.array([('PS' in self.A.tags[j]) for j in range(self.A.ndet)], dtype=bool)
        print('%s %s: %d locations, analyzer %.0fs' % (name, noise, len(self.locs), time.time() - t0), flush=True)
        # fault list in engine order
        fl = []
        for l, (op, rate, tg, tick) in enumerate(self.locs):
            if rate <= 0:
                continue
            for k in range(NP[op]):
                fl.append((l, k))
        self.faults = fl
        self.fidx = {f: i for i, f in enumerate(fl)}
        self.rf = np.array([self.locs[l][1] / NP[self.locs[l][0]] for l, k in fl])
        self.tag = '%s_%s' % (name, noise)
        os.makedirs(CEN + '/res', exist_ok=True)
        os.makedirs(CEN + '/tmp', exist_ok=True)

    def run_engine(self, samples, lo=None, hi=None, seed=1, tag='main'):
        out = '%s/tmp/%s.%s.jsonl' % (CEN, self.tag, tag)
        cmd = [ENG, self.pir, 'single', 'samples=%d' % samples, 'dump=1', 'abort=0', 'seed=%d' % seed, 'out=' + out]
        if lo is not None:
            cmd += ['loc_lo=%d' % lo, 'loc_hi=%d' % hi]
        t0 = time.time()
        r = subprocess.run(cmd, capture_output=True, text=True, check=True)
        agg = json.loads(r.stdout.strip().splitlines()[-1])
        return out, agg, time.time() - t0

    def process(self, path, accf):
        """per shot: fault index, sample, accepted, reason code (-1 accepted), flag bits; for accepted shots the
        fault index and fired detector ids. Accepted shot lines go to accf."""
        fi, smp, acc, rea, flags, accd = [], [], [], [], [], []
        lines, heads = [], []

        def flush():
            if not lines:
                return
            st = [json.loads(s) for s in lines]
            good = [i for i, d in enumerate(st) if d.get('st') in ('accepted', 'completed') and 'fin' in d]
            tmp = '%s/tmp/%s.batch.jsonl' % (CEN, self.tag)
            with open(tmp, 'w') as fh:
                for i in good:
                    fh.write(lines[i] + NL)
            sh = self.A.load(tmp)
            assert len(sh['ok']) == len(good)
            D = sh['D']
            ps = D[:, self.ps].any(axis=1)
            tl = self.A.cser.accept_matrix2(D)
            lam, syn0 = self.A.catfinal.decode([st[i]['fin'] for i in good], correct=False)
            mine = (lam == 1) & syn0 & tl & ~ps
            assert np.array_equal(mine, sh['ok']), 'acceptance mismatch'
            code = np.full(len(good), -1)
            code[(lam != 1)] = 3
            code[~syn0] = 2
            code[~tl] = 1
            code[ps] = 0
            cmap = {g: j for j, g in enumerate(good)}
            for i, h in enumerate(heads):
                f = self.fidx[(h['loc'], h['k'])]
                l = h['loc']
                assert h['op'] == self.locs[l][0] and h['tick'] == self.locs[l][3], (h, self.locs[l])
                fi.append(f); smp.append(h['sample'])
                j = cmap.get(i)
                if j is None:
                    acc.append(False); rea.append(4); flags.append(0)
                    continue
                ok = bool(sh['ok'][j])
                acc.append(ok); rea.append(int(code[j]))
                flags.append(int(ps[j]) | (int(not tl[j]) << 1) | (int(not syn0[j]) << 2) | (int(lam[j] != 1) << 3))
                if ok:
                    accf.write('%d %d %s' % (h['loc'], h['k'], lines[i]) + NL)
                    accd.append((f, np.flatnonzero(D[j])))
            lines.clear(); heads.clear()

        with open(path) as fh:
            for line in fh:
                i = line.index(',"shot":')
                heads.append(json.loads(line[:i] + '}'))
                lines.append(line[i + 8:].rstrip(NL))
                if len(lines) >= BATCH:
                    flush()
        flush()
        return dict(fi=np.array(fi, dtype=np.int64), smp=np.array(smp, dtype=np.int64), acc=np.array(acc, dtype=bool),
                    rea=np.array(rea, dtype=np.int64), flg=np.array(flags, dtype=np.int64), accd=accd)

    def tally(self, r, nF):
        fi = r['fi']
        S = np.bincount(fi, minlength=nF)
        nrej = np.bincount(fi, weights=~r['acc'], minlength=nF)
        R = np.zeros((nF, len(REASONS)))
        for c in range(len(REASONS)):
            R[:, c] = np.bincount(fi, weights=(r['rea'] == c), minlength=nF)
        FL = np.zeros((nF, 4))
        for b in range(4):
            FL[:, b] = np.bincount(fi, weights=((r['flg'] >> b) & 1), minlength=nF)
        return S, nrej, R, FL

    def census(self, samples, refine):
        t0 = time.time()
        nF = len(self.faults)
        accf = gzip.open('%s/res/%s.acc.jsonl.gz' % (CEN, self.tag), 'wt')
        out, agg, dt = self.run_engine(samples)
        print('engine single: %d faults x %d samples in %.0fs %s' % (agg['faults'], samples, dt, agg['status_hist']),
              flush=True)
        assert agg['faults'] == nF
        r1 = self.process(out, accf)
        os.remove(out)
        S, nrej, R, FL = self.tally(r1, nF)
        assert (S == samples).all()
        mixed = (nrej > 0) & (nrej < S)
        info = dict(samples=samples, engine_seconds=dt, status_hist=agg['status_hist'], n_mixed_first=int(mixed.sum()),
                    B_first=float(np.sum(self.rf / self.p * nrej / S)))
        print('pass 1: %d of %d faults mixed, B %.3f, %.0fs' % (mixed.sum(), nF, info['B_first'], time.time() - t0),
              flush=True)
        refined = np.zeros(nF, dtype=bool)
        acc2 = []
        if refine and mixed.any():
            t1 = time.time()
            mlocs = sorted(set(self.faults[f][0] for f in np.flatnonzero(mixed)))
            st2 = {}
            for l in mlocs:
                o2, a2, _ = self.run_engine(refine, l, l + 1, seed=1000003 + l, tag='ref')
                r2 = self.process(o2, accf)
                os.remove(o2)
                S2, n2, R2, F2 = self.tally(r2, nF)
                sel = S2 > 0
                S[sel], nrej[sel], R[sel], FL[sel] = S2[sel], n2[sel], R2[sel], F2[sel]
                refined |= sel
                acc2 += r2['accd']
                for k_, v in a2['status_hist'].items():
                    st2[k_] = st2.get(k_, 0) + v
            info.update(refine_samples=refine, refine_locations=len(mlocs), refine_faults=int(refined.sum()),
                        refine_seconds=time.time() - t1, refine_status_hist=st2,
                        n_mixed_after=int(np.sum((nrej > 0) & (nrej < S))))
            print('refined %d locations (%d faults) with %d samples in %.0fs' % (len(mlocs), refined.sum(), refine,
                                                                                 time.time() - t1), flush=True)
        accf.close()
        # first-order f1 for TransientExtras: rate-weighted frequency of each detector among accepted shots
        wacc = np.zeros(self.A.ndet)
        for f, d in r1['accd']:
            if not refined[f]:
                wacc[d] += self.rf[f] / S[f]
        for f, d in acc2:
            wacc[d] += self.rf[f] / S[f]
        self.S, self.nrej, self.R, self.FL, self.wacc, self.info = S, nrej, R, FL, wacc, info

    def summary(self):
        p = self.p
        nF = len(self.faults)
        prej = self.nrej / self.S
        wB = self.rf / p * prej                      # contribution of each fault to B
        B = float(wB.sum())
        se = float(math.sqrt(np.sum((self.rf / p) ** 2 * prej * (1 - prej) / self.S)))
        loc_of = np.array([l for l, k in self.faults])
        RW = np.array([role_weights(self.locs[l][0], k, self.qroles[l]) for l, k in self.faults])
        st = np.array([STAGES.index(self.stage[l]) for l, k in self.faults])
        by_role = {r: float(np.sum(wB * RW[:, i])) for i, r in enumerate(ROLES)}
        by_stage = {s: float(wB[st == i].sum()) for i, s in enumerate(STAGES)}
        cross = {s: {r: float(np.sum(wB[st == i] * RW[st == i, j])) for j, r in enumerate(ROLES)}
                 for i, s in enumerate(STAGES)}
        frac_reason = self.R / self.S[:, None]
        by_reason = {r: float(np.sum(self.rf / p * frac_reason[:, c])) for c, r in enumerate(REASONS)}
        flagn = ['ps', 'pass_rule', 'final_syn', 'lambda']
        by_flag = {r: float(np.sum(self.rf / p * self.FL[:, b] / self.S)) for b, r in enumerate(flagn)}
        ops = sorted(set(o for o, *_ in self.locs))
        by_op = {o: float(wB[np.array([self.locs[l][0] == o for l in loc_of])].sum()) for o in ops}
        tot_rate = float(np.sum(self.rf) / p)
        acc_always = int(np.sum(self.nrej == 0)); rej_always = int(np.sum(self.nrej == self.S))
        out = dict(name=self.name, noise=self.noise, p_circuit=p, nloc=len(self.locs), nfaults=nF,
                   sum_rate_over_p=tot_rate, B=B, B_stderr=se, by_role=by_role, by_stage=by_stage,
                   stage_role=cross, by_reason_exclusive=by_reason, by_reason_any=by_flag, by_op=by_op,
                   faults_accepted_always=acc_always, faults_rejected_always=rej_always,
                   faults_mixed=int(nF - acc_always - rej_always),
                   accepted_fault_weight=float(np.sum(self.rf / p * (1 - prej))),
                   stage_bounds=self.bounds, q=self.q, **self.info)
        np.savez_compressed('%s/res/%s.faults.npz' % (CEN, self.tag), loc=loc_of,
                            k=np.array([k for l, k in self.faults]), rf=self.rf, S=self.S, nrej=self.nrej, R=self.R,
                            FL=self.FL, stage=st, RW=RW, op=np.array([self.locs[l][0] for l in loc_of]),
                            tick=np.array([self.locs[l][3] for l in loc_of]))
        self.out = out
        return out

    def safety(self, Bp):
        """decode every accepted shot as t60t.py does; report 1-F"""
        t0 = time.time()
        A = self.A
        mX, mZ = A.m['X'], A.m['Z']
        lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
        TE = TransientExtras(self.pir, lgZ, mZ, self.q, kappa=0.2, scale=1.0)
        n_fit = 1e5 * math.exp(-Bp)
        TE.f1 = {TE.det_ks[int(d)]: max(float(self.wacc[int(d)]), 0.5 / n_fit) for d in TE.cat_dets}
        TE.n_fit = n_fit
        f1scale = {}
        res = dict(n_acc_shots=0, n_fail=0, n_fail_no_transients=0, max_infid=0.0, max_infid_no_transients=0.0,
                   fails=[], n_with_extras=0, f1_floor=0.5 / n_fit, n_fit=n_fit)
        alt = {}
        for sc in (0.1, 10.0):
            alt[sc] = {k: v * sc for k, v in TE.f1.items()}
        res['n_fail_f1x0.1'] = res['n_fail_f1x10'] = 0
        res['max_infid_f1x0.1'] = res['max_infid_f1x10'] = 0.0
        accpath = '%s/res/%s.acc.jsonl.gz' % (CEN, self.tag)
        tmp = '%s/tmp/%s.dec.jsonl' % (CEN, self.tag)
        base_f1 = TE.f1

        def run(lines, heads):
            with open(tmp, 'w') as fh:
                for s in lines:
                    fh.write(s + '\n')
            sh = A.load(tmp)
            ok = sh['ok']
            assert ok.all(), 'an accepted shot is not accepted on reload'
            idx = np.flatnonzero(ok)
            dec = A.decode(sh, only=ok)
            Dok = sh['D'][idx]
            sZ = mZ.syndromes(Dok)
            pZ0, gZ0 = lgZ.decode(sZ)
            Xz = rows_for(lgZ, sZ)
            a = dec['a'][idx]; b0 = dec['b'][idx]; F0 = dec['F'][idx]
            out = {}
            for lab, f1 in (('base', base_f1), ('x0.1', alt[0.1]), ('x10', alt[10.0])):
                TE.f1 = f1
                exs = [TE.extras(Dok[i]) for i in range(len(idx))]
                pZ, gZ, pwZ = decode_with_extras(lgZ, Xz, exs)
                bz = b0 ^ pZ0 ^ pZ
                F = fidelity(sh['psi'][idx], a, bz)
                out[lab] = (F, sum(1 for e in exs if e))
            TE.f1 = base_f1
            F = out['base'][0]
            res['n_acc_shots'] += len(idx)
            res['n_with_extras'] += out['base'][1]
            inf = 1 - F; inf0 = 1 - F0
            res['n_fail'] += int((inf > FAILF).sum())
            res['n_fail_no_transients'] += int((inf0 > FAILF).sum())
            res['max_infid'] = max(res['max_infid'], float(inf.max()))
            res['max_infid_no_transients'] = max(res['max_infid_no_transients'], float(inf0.max()))
            for lab in ('x0.1', 'x10'):
                ii = 1 - out[lab][0]
                res['n_fail_f1' + lab] += int((ii > FAILF).sum())
                res['max_infid_f1' + lab] = max(res['max_infid_f1' + lab], float(ii.max()))
            for i in np.flatnonzero((inf > FAILF) | (inf0 > FAILF)):
                l, k = heads[i]
                op, rate, tg, tick = self.locs[l]
                res['fails'].append(dict(loc=l, k=k, op=op, tick=tick, targets=list(tg), pauli=pauli(op, k),
                                         F=float(F[i]), F_no_transients=float(F0[i]), gX=float(dec['gX'][idx][i]),
                                         det=[int(x) for x in np.flatnonzero(Dok[i])]))

        lines, heads = [], []
        with gzip.open(accpath, 'rt') as fh:
            for line in fh:
                l, k, s = line.split(' ', 2)
                heads.append((int(l), int(k)))
                lines.append(s.rstrip('\n'))
                if len(lines) >= BATCH:
                    run(lines, heads); lines, heads = [], []
        if lines:
            run(lines, heads)
        res['seconds'] = time.time() - t0
        res['fails'] = res['fails'][:200]
        print('safety: %d accepted shots, %d with 1-F > 1e-6 (%d without transients), max 1-F %.3g, %.0fs'
              % (res['n_acc_shots'], res['n_fail'], res['n_fail_no_transients'], res['max_infid'], res['seconds']),
              flush=True)
        return res


def main():
    a = sys.argv[1:]
    samples, refine, p = 8, 0, '0.001'
    if '--samples' in a:
        i = a.index('--samples'); samples = int(a[i + 1]); del a[i:i + 2]
    if '--refine' in a:
        i = a.index('--refine'); refine = int(a[i + 1]); del a[i:i + 2]
    if '--p' in a:
        i = a.index('--p'); p = a[i + 1]; del a[i:i + 2]
    name, noise = a
    C = Census(name, noise, p)
    C.census(samples, refine)
    out = C.summary()
    print('B = %.2f +- %.2f (sum r/p %.0f), reasons %s' % (out['B'], out['B_stderr'], out['sum_rate_over_p'],
                                                          {k: round(v, 2) for k, v in out['by_reason_exclusive'].items()}),
          flush=True)
    out['safety'] = C.safety(out['B'] * C.p)
    json.dump(out, open('%s/res/%s.json' % (CEN, C.tag), 'w'), indent=1)


if __name__ == '__main__':
    main()
