import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
tag = sys.argv[1]; name = sys.argv[2]
b = np.load('%s/%s.base.npz' % (OUT, tag))
z = np.load('%s/%s.dec_%s.npz' % (OUT, tag, name))
F = z['F']; bad = 1 - F > 1e-6
wX = b['sX'].sum(1); wZ = b['sZ'].sum(1)
print('zero syndrome both sectors: %d shots, failures %d' % (((wX == 0) & (wZ == 0)).sum(), (bad & (wX == 0) & (wZ == 0)).sum()))
print('failures with F=0.25 (Xbar) %d, F=0 (Zbar) %d, F=0.75 %d, other %d' % ((np.abs(F-0.25)<1e-6).sum(), (F<1e-6).sum(), (np.abs(F-0.75)<1e-6).sum(), (bad & (np.abs(F-0.25)>1e-6) & (F>1e-6) & (np.abs(F-0.75)>1e-6)).sum()))
est = est_of(name, z['gX'], z['gZ'])
o = np.argsort(est, kind='stable')
print('first 10 failures in score order: rank, est, gX, gZ, |sX|, |sZ|, wX(lo,hi), wZ(lo,hi), F, predX ok?, predZ ok?')
k = 0
for r, i in enumerate(o):
    if bad[i]:
        print(r, '%.2e' % est[i], '%.1f %.1f' % (z['gX'][i], z['gZ'][i]), wX[i], wZ[i], np.round(z['wX'][i], 1), np.round(z['wZ'][i], 1), '%.3f' % F[i])
        k += 1
        if k >= 10: break
gX = z['gX']; gZ = z['gZ']
print('gap quantiles X', np.percentile(gX[np.isfinite(gX)], [10, 50, 90]), 'inf count', np.isinf(gX).sum(), 'zero', (gX == 0).sum())
print('gap quantiles Z', np.percentile(gZ[np.isfinite(gZ)], [10, 50, 90]), 'inf count', np.isinf(gZ).sum())
# failure rate vs syndrome weight
for lo, hi in ((0, 1), (1, 5), (5, 10), (10, 15), (15, 20), (20, 30), (30, 100)):
    m = (wX + wZ >= lo) & (wX + wZ < hi)
    print('|s| in [%d,%d): %d shots, fail %.4f' % (lo, hi, m.sum(), bad[m].mean() if m.sum() else 0))
