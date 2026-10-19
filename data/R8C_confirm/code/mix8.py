"""Catalyst restart priced from hist8 summaries (R7D restart_mix.py at bin level).  First tries come from the base
pool, retries from the W2 pool (outer preparation two rounds longer), each conditional on a passed catalyst
preparation.  Per outer-code attempt Y(c) = (1-f) n0(c)/N0ok + f n1(c)/N1ok, P(c) the weighted mean of 1 - F,
f = CPREP abort fraction of the base pool.  Cuts at bin edges (a bin's failures count once any shot of it is kept).
Also the unpaired test of the waiting cost at fixed conditional yield (R7D compare7 rule).
    python mix8.py [--arm grow:ZM+C] [--vwait 206] [--json out.json] --base <summary> ... --w2 <summary> ..."""
import sys, json
import numpy as np
from scipy.stats import chi2, binomtest
a = sys.argv[1:]
arm = 'grow:ZM+C'; vwait = 206.0; jout = None
for key in ('--arm', '--vwait', '--json'):
    if key in a:
        i = a.index(key); v = a[i + 1]; a = a[:i] + a[i + 2:]
        if key == '--arm': arm = v
        elif key == '--vwait': vwait = float(v)
        else: jout = v
i0, i1 = a.index('--base'), a.index('--w2')
fb, fw = a[i0 + 1:i1], a[i1 + 1:]
def pool(fs):
    S = [json.load(open(f)) for f in fs]
    nt = sum(s['n_total'] for s in S); nc = sum(s['n_cprep'] for s in S)
    acc = {}; VR = 0.0
    for s in S:
        A = s['arms'][arm]
        for b, n, k, sb in A['bins']:
            e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += sb
        VR += A['VR'] if A.get('VR') is not None else float('nan')
    return acc, nt, nc, VR, sum(s['n_chunks'] for s in S)
A0, nt0, nc0, VR0, ch0 = pool(fb)
A1, nt1, nc1, VR1, ch1 = pool(fw)
f = nc0 / nt0
N0, N1 = nt0 - nc0, nt1 - nc1
bins = sorted(set(A0) | set(A1))
g = lambda A, j: np.array([A.get(b, [0, 0, 0.0])[j] for b in bins], float)
n0, k0, s0 = g(A0, 0), g(A0, 1), g(A0, 2)
n1, k1, s1 = g(A1, 0), g(A1, 1), g(A1, 2)
w0, w1 = (1 - f) / N0, f / N1
Y = np.cumsum(w0 * n0 + w1 * n1); PP = np.cumsum(w0 * s0 + w1 * s1) / np.maximum(Y, 1e-300)
K0, K1 = np.cumsum(k0), np.cumsum(k1)
V_att = (VR0 + nc0 * vwait) / N0          # qudit-rounds per outer-code attempt (restart bookkeeping, base pool)
ul = lambda kk: 0.5 * chi2.ppf(0.9, 2 * (kk + 1))
res = dict(arm=arm, f=f, base=dict(n_total=nt0, n_cprep=nc0, chunks=ch0), w2=dict(n_total=nt1, n_cprep=nc1, chunks=ch1),
           Ymax=float(Y[-1]), V_per_attempt=V_att, y_at_p={}, tests=[])
for t in (1e-5, 3e-6, 1e-6, 3e-7, 1e-7):
    ok = np.flatnonzero(PP <= t)
    if len(ok):
        j = ok[-1]
        # effective accepted count for a Poisson limit: kept shots of both pools, weighted to the mixture
        neff = Y[j] / max(w0, w1) if False else (np.cumsum(n0)[j] + np.cumsum(n1)[j])
        res['y_at_p'][str(t)] = dict(Y=float(Y[j]), P=float(PP[j]), k_base=int(K0[j]), k_w2=int(K1[j]),
                                     y_first=float(np.cumsum(n0)[j] / N0), y_retry=float(np.cumsum(n1)[j] / N1),
                                     V_out=float(V_att / Y[j]))
# conditional yields of each pool alone at fixed Yc, unpaired conditional binomial test
C0, C1 = np.cumsum(n0) / N0, np.cumsum(n1) / N1
for Yc in (0.65, 0.6, 0.55, 0.5, 0.45, 0.4, 0.35, 0.3, 0.25, 0.2, 0.15, 0.1):
    j0 = np.searchsorted(C0, Yc); j1 = np.searchsorted(C1, Yc)
    if j0 < len(bins) and j1 < len(bins):
        a0, a1 = int(K0[j0]), int(K1[j1]); m0, m1 = int(np.cumsum(n0)[j0]), int(np.cumsum(n1)[j1])
        pv = binomtest(a1, a0 + a1, m1 / (m0 + m1)).pvalue if a0 + a1 else 1.0
        res['tests'].append(dict(Yc=Yc, k_base=a0, n_base=m0, k_w2=a1, n_w2=m1, p=pv))
res['ymax_cond_base'] = float(C0[-1]); res['ymax_cond_w2'] = float(C1[-1])
print('%s: f %.4f, base %d chunks %d attempts, W2 %d chunks %d attempts' % (arm, f, ch0, nt0, ch1, nt1))
print('  cond Ymax base %.4f W2 %.4f | ' % (C0[-1], C1[-1]) + ' | '.join(
    'Yc%.2f %d/%d vs %d/%d p=%.2g' % (t['Yc'], t['k_base'], t['n_base'], t['k_w2'], t['n_w2'], t['p']) for t in res['tests']))
print('  mixture Ymax %.4f ' % Y[-1] + ' '.join('Y@%s=%.4f(k %d+%d, V/out %.0f)' % (t, e['Y'], e['k_base'], e['k_w2'], e['V_out'])
                                              for t, e in res['y_at_p'].items()))
if jout:
    json.dump(res, open(jout, 'w'), indent=1)
