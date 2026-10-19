"""R10A2: growth-arm comparison on the same pass chunks.  python3 cmpgrow.py <hist A.json> <hist B.json> [...]
Prints, per summary, the grow:ZM+C failures at fixed per-attempt yields (cut at bin edges, conservative), Y at P, and
the pass:C row for reference."""
import sys, json
import numpy as np
YS = (0.2, 0.25, 0.3, 0.35, 0.38, 0.4, 0.42)
PS = (1e-5, 3e-6, 1e-6)
for f in sys.argv[1:]:
    d = json.load(open(f)); N = d['n_total']
    for arm in ('pass:C', 'grow:ZM+C'):
        a = d['arms'][arm]; b = sorted(a['bins'])
        n = np.array([x[1] for x in b]); k = np.array([x[2] for x in b]); s = np.array([x[3] for x in b])
        cn, ck, cs = np.cumsum(n), np.cumsum(k), np.cumsum(s)
        row = []
        for y in YS:
            i = np.searchsorted(cn, y * N)          # first bin edge reaching y
            i = min(i, len(cn) - 1)
            row.append('Y%.2f:k%d' % (y, ck[i]))
        yp = []
        for P in PS:
            ok = np.flatnonzero(cs / np.maximum(cn, 1) <= P)
            # largest prefix with mean infidelity <= P (bins cut at edges)
            j = ok.max() if len(ok) else -1
            yp.append('Y@%.0e %.3f(k%d)' % (P, cn[j] / N if j >= 0 else 0, ck[j] if j >= 0 else 0))
        print('%-28s %-9s N %d Ymax %.3f kall %d | %s | %s' % (f.split('/')[-1][:28], arm, N, cn[-1] / N, ck[-1], ' '.join(row), ' '.join(yp)))
