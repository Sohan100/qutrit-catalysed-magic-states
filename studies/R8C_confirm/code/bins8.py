"""Print cumulative rows (bin edge, N, K, P, Y per attempt) of pooled hist8 summaries for one arm.
    python bins8.py <arm> <nrows> <hist.json> ..."""
import sys, json
import numpy as np
arm, nrows, fs = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
S = [json.load(open(f)) for f in fs]
nt = sum(s['n_total'] for s in S); acc = {}
for s in S:
    for b, n, k, sb in s['arms'][arm]['bins']:
        e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += sb
bins = sorted(acc); n = np.array([acc[b][0] for b in bins], float); k = np.array([acc[b][1] for b in bins], float)
sb = np.array([acc[b][2] for b in bins]); N = np.cumsum(n); K = np.cumsum(k); P = np.cumsum(sb) / N
W = S[0]['W']
for i in range(min(nrows, len(bins))):
    print('%8.2f n %7d k %3d | N %8d K %4d Y %.4f P %.2e' % (bins[i] * W, n[i], k[i], N[i], K[i], N[i] / nt, P[i]))
