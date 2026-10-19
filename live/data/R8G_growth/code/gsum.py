# Summary of gforce.py outputs (agent R8G_growth): per gX cut, the forced estimate of the class-G X-sector contribution
# E_p[(1 - F) 1{X wrong, gX >= c, N3 >= 1}] per growth shot (class G = some G3 core present, pass without named cores),
# with the number of failing shots behind it and a 90% upper limit (R7F rule: U(k) times the largest weight among
# shots that could enter, here max w over the forced shots at that cut), or natural direct counts by class.
#   python3 gsum.py <gforce out.npz> [...]
import sys, json
import numpy as np
from scipy.stats import chi2
U = lambda k: 0.5 * chi2.ppf(0.9, 2 * (k + 1))
CUTS = [0, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 150]
for f in sys.argv[1:]:
    z = np.load(f)
    nat = str(z['mode']) == 'natural'
    n = len(z['w']); w = z['w']; bad = z['bad']; gX = z['gX']; N = z['N']
    fail = bad > 1e-6
    print('== %s: %s, %d shots, R3..5 %s' % (f, z['mode'], n, z['R']))
    for c in CUTS:
        m = fail & (gX >= c)
        if nat:
            g = m & (N[:, 0] > 0)
            print('%4d dB | all %d (%.2e per shot) | class G %d | not G %d' % (c, m.sum(), m.sum() / n, g.sum(), (m & ~g).sum()))
        else:
            est = float((w * bad * m).sum() / n)
            # 90% limit: U(k) times the mean weight of the failing shots (or the max weight when k = 0)
            k = int(m.sum())
            wmax = float(w.max())
            hi = (U(k) / max(k, 1)) * est if k else U(0) * wmax / n
            fams = {int(x): int((m & (z['fam'] == x)).sum()) for x in (3, 4, 5)}
            print('%4d dB | k %5d | est %.3e per growth shot [hi %.2e] | by family drawn %s | N5>0 %d' % (
                c, k, est, hi, fams, int((m & (N[:, 2] > 0)).sum())))
