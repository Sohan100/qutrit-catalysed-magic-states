"""R10A2 scoreboard from hist10 summaries (merge8 rules: per-attempt yield, cuts at bin edges, failures 1 - F > 1e-6,
P = mean infidelity of the kept shots, 90% Poisson upper limits as dmc_lib, V/out in qudit-rounds).
    python3 score10.py <arm> <hist.json> [...]
Prints Y at P (1e-5, 3e-6, 1e-6) with k, P_hi and V/out; P at matched yields; and conditional binomial tests of the
failure rate at the s7fg point of R9V (5 failures in 178k kept at Y 0.297)."""
import sys, json
import numpy as np
from scipy.stats import chi2, binom
arm = sys.argv[1]; S = [json.load(open(f)) for f in sys.argv[2:]]
N = sum(s['n_total'] for s in S)
bins = {}
V = 0.0
for s in S:
    a = s['arms'][arm]
    V += a['V'] if a.get('V') else 0.0          # hist V is the total volume of the arm's attempts
    for b, n, k, inf in a['bins']:
        x = bins.setdefault(b, [0, 0, 0.0]); x[0] += n; x[1] += k; x[2] += inf
nacc = sum(s['arms'][arm]['n_acc'] for s in S)
ks = sorted(bins); n = np.array([bins[b][0] for b in ks]); k = np.array([bins[b][1] for b in ks]); inf = np.array([bins[b][2] for b in ks])
cn, ck, ci = np.cumsum(n), np.cumsum(k), np.cumsum(inf)
ul = lambda kk: 0.5 * chi2.ppf(0.9, 2 * (kk + 1))
print('%s N %d Ymax %.4f k_all %d' % (arm, N, cn[-1] / N, ck[-1]))
for P in (1e-5, 3e-6, 1e-6):
    ok = np.flatnonzero(ci / np.maximum(cn, 1) <= P)
    j = ok.max() if len(ok) else -1
    if j < 0:
        print('  Y@%.0e none' % P); continue
    Y = cn[j] / N
    print('  Y@%.0e %.4f (k%d, P %.2e, P90 %.2e, V/out %.0f)' % (P, Y, ck[j], ci[j] / cn[j], ul(ck[j]) / cn[j], V / cn[j]))
for y in (0.20, 0.25, 0.258, 0.292, 0.297, 0.30, 0.35, 0.40, 0.411, 0.42):
    i = min(np.searchsorted(cn, y * N), len(cn) - 1)
    print('  P(Y=%.3f) = %.2e [90%% %.2e] (k%d in %d kept)' % (y, ci[i] / cn[i], ul(ck[i]) / cn[i], ck[i], cn[i]))
i = min(np.searchsorted(cn, 0.297 * N), len(cn) - 1)
k1, n1, k2, n2 = int(ck[i]), int(cn[i]), 5, 178000
pv = binom.cdf(k1, k1 + k2, n1 / (n1 + n2)) if k1 + k2 else 1.0
print('  vs s7fg at Y 0.297 (5 in 178k): ours k%d in %d, one-sided conditional binomial p = %.3g' % (k1, n1, pv))
