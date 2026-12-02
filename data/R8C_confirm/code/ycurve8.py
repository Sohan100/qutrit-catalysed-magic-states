"""Rows of the pooled hist8 curve at yield steps (per attempt, cuts at bin edges): cut, N, K, P, P_hi90.
    python ycurve8.py <arm> <ystep> <ymax> <hist.json> ..."""
import sys, json
import numpy as np
from scipy.stats import chi2
arm, ys, ym, fs = sys.argv[1], float(sys.argv[2]), float(sys.argv[3]), sys.argv[4:]
S = [json.load(open(f)) for f in fs]
nt = sum(s['n_total'] for s in S); acc = {}
for s in S:
    for b, n, k, sb in s['arms'][arm]['bins']:
        e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += sb
bins = sorted(acc); n = np.array([acc[b][0] for b in bins], float); k = np.array([acc[b][1] for b in bins], float)
sb = np.array([acc[b][2] for b in bins]); N = np.cumsum(n); K = np.cumsum(k); P = np.cumsum(sb) / N
W = S[0]['W']; ul = lambda kk: 0.5 * chi2.ppf(0.9, 2 * (kk + 1))
print('attempts', nt, 'n_acc', int(N[-1]))
y = ys
while y <= ym + 1e-12:
    j = np.searchsorted(N, y * nt)
    if j >= len(N): break
    print('Y %.3f cut %8.2f N %8d K %4d P %.2e P_hi %.2e' % (N[j] / nt, bins[j] * W, N[j], K[j], P[j], ul(K[j]) / N[j]))
    y += ys
