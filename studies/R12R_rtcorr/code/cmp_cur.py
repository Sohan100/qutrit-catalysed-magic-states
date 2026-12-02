"""R12R: matched-yield failure rates of two hist files (arm grow:ZM+C), with the one-sided conditional binomial p
(H1: the first fails less often).   python3 cmp_cur.py <cand hist> <ref hist> <Y list>"""
import sys, json
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/R11Y_yield/code')
import sb
A = 'grow:ZM+C'
def curve(f):
    H = json.load(open(f)); b = sb.bins_of(H, A); N = H['n_total']
    ks = sorted(b); n = np.cumsum([b[k][0] for k in ks]); k = np.cumsum([b[k][1] for k in ks]); s = np.cumsum([b[k][2] for k in ks])
    return N, n, k, s
c, r = curve(sys.argv[1]), curve(sys.argv[2])
print('candidate N %d, reference N %d' % (c[0], r[0]))
for y in map(float, sys.argv[3].split(',')):
    out = []
    for N, n, k, s in (c, r):
        i = min(np.searchsorted(n, y * N), len(n) - 1)
        out.append((int(k[i]), int(n[i]), s[i] / n[i]))
    p = sb.cond_binom(out[0][0], out[0][1], out[1][0], out[1][1])
    print('  Y %.4f: cand P %.2e (k%d of %d) | ref P %.2e (k%d of %d) | p %.3g' % (y, out[0][2], out[0][0], out[0][1], out[1][2], out[1][0], out[1][1], p))
