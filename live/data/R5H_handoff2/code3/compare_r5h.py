"""Decision table of the set-2 hand-off: candidate arms against the Z2G baseline (agent R5H).

    python3 compare_r5h.py <out.json> --W 20 --safe SI1000=<json>,SD6=<json> --base <label>=<npz,...> \
        --arm <name>:<rule>=<npz,...> [--arm ...]
rule K0 or K1 (summ_r5h.rules).  The baseline is Z2G (K0 on run_r4h.py or run_r5h.py outputs).
Per arm: N_total, n_acc, Ymax, Y@P = 1e-4 and 1e-5 (running mean, as R4H), P at the yields of the list with 90%
Poisson limits (dmc_lib), and the unpaired conditional binomial test of the failure counts against the baseline at
each matched yield (H0: equal failure rates; given k = k_arm + k_base, k_arm ~ Bin(k, n_arm / (n_arm + n_base))),
plus the two-sided binomial test of the acceptance fractions (yield)."""
import json, sys, glob, os
import numpy as np
from scipy.stats import binom, binomtest
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import summ_r5h as S
from dmc_lib import Point

YS = (0.15, 0.1, 0.07, 0.05, 0.03, 0.02, 0.015, 0.01, 0.007, 0.005, 0.003, 0.002, 0.001)


def files_of(spec):
    return [f for g in spec.split(',') for f in sorted(glob.glob(g))]


def arm_point(files, rule, W, safe_paths, noise):
    o, nt, vh, fs, rr = S.load(files)
    safe = S.safe_set(safe_paths.get(noise), fs)
    R, frac = S.rules(o, W, safe)
    est, bad = R[rule]
    return est, bad, nt, rr, frac, len(o['shot'])


def cond_binom(k1, n1, k0, n0):
    k = k1 + k0
    if k == 0:
        return 1.0
    return float(binomtest(k1, k, n1 / (n1 + n0)).pvalue)


def main():
    a = sys.argv[1:]
    out = a[0]
    W = float(a[a.index('--W') + 1]) if '--W' in a else 20.0
    safe_paths = dict(kv.split('=') for kv in a[a.index('--safe') + 1].split(',')) if '--safe' in a else {}
    bl, bspec = a[a.index('--base') + 1].split('=', 1)
    noise = bl.split('.')[1]
    arms = []
    for i, x in enumerate(a):
        if x == '--arm':
            nm, spec = a[i + 1].split('=', 1)
            name, rule = nm.split(':')
            arms.append((name, rule, spec))
    res = {'point': bl, 'W': W, 'arms': {}}
    e0, b0, n0t, r0, f0, s0 = arm_point(files_of(bspec), 'K0', W, safe_paths, noise)
    p0 = Point(e0, b0, n0t)
    allarms = [('Z2G', 'K0', None, (e0, b0, n0t, r0, f0, s0))] + [(n, r_, s, None) for n, r_, s in arms]
    for name, rule, spec, pre in allarms:
        e, b, nt, rr, fr, sok = pre if pre is not None else arm_point(files_of(spec), rule, W, safe_paths, noise)
        pt = Point(e, b, nt)
        acc = np.isfinite(e)
        row = dict(rule=rule, r=rr, N_total=nt, pass_ok=sok, n_acc=int(acc.sum()), Ymax=float(acc.sum() / nt),
                   k_all=int((acc & (b > S.FAIL)).sum()), frac=fr, y_at_p={}, at_y={})
        for t in (1e-4, 1e-5):
            x = S.y_at_p(pt, t)
            row['y_at_p'][str(t)] = None if x is None else dict(Y=x['A'], k=x['k'], n=x['n_acc'])
        for Y in YS:
            x = pt.at_yield(Y); x0 = p0.at_yield(Y)
            if x is None:
                continue
            d = dict(P=x['P'], P_hi=x['P_hi'], k=x['k'], n=x['n_acc'])
            if x0 is not None and name != 'Z2G':
                d['base_k'] = x0['k']; d['base_n'] = x0['n_acc']; d['base_P_hi'] = x0['P_hi']
                d['p_cond'] = cond_binom(x['k'], x['n_acc'], x0['k'], x0['n_acc'])
            row['at_y'][str(Y)] = d
        if name != 'Z2G':
            na, nb = int(acc.sum()), int(np.isfinite(e0).sum())
            # acceptance fraction against the baseline's (two-sided exact test of the arm's count at the base rate)
            row['p_yield'] = float(binomtest(na, nt, nb / n0t).pvalue) if nt else None
            row['Ymax_ratio'] = (na / nt) / (nb / n0t) if nb else None
        res['arms'][name] = row
        yp = row['y_at_p']
        print('%-10s %s r%s N %7d acc %5d Ymax %.5f k %d  Y@1e-4 %s  Y@1e-5 %s%s' % (
            name, rule, rr, nt, row['n_acc'], row['Ymax'], row['k_all'],
            '%.5f' % yp['0.0001']['Y'] if yp['0.0001'] else '-', '%.5f' % yp['1e-05']['Y'] if yp['1e-05'] else '-',
            ('  x%.2f (p %.1g)' % (row['Ymax_ratio'], row['p_yield'])) if name != 'Z2G' else ''))
    json.dump(res, open(out, 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
