# decode shots that failed only lambda as if lambda had read 1 (masked readout): gaps, posterior and the fidelity the
# output would have had
import sys, json, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.soft import SoftAnalyzer
from post.liftgap import LiftGap2
path, shots_file, out = sys.argv[1], sys.argv[2], sys.argv[3]
A = SoftAnalyzer(path, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=float(sys.argv[4]), rej_mode='mark')
mX, mZ = A.m['X'], A.m['Z']
lgX = mX.ilp
lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
sh = A.load(shots_file)
ok = np.ones(len(sh['ok']), dtype=bool)          # every row here passed all checks except lambda
dec = A.decode(sh, only=ok)
sX = mX.syndromes(sh['D']); sZ = mZ.syndromes(sh['D'])
_, pwX = lgX.soft_decode(sX); _, pwZ = lgZ.soft_decode(sZ)
pZl, gZl = lgZ.decode(sZ)
F = dec['F']; gX = dec['gX']; gZ = gZl
np.savez(out, gX=gX, gZ=gZ, F=F, pwX=pwX, pwZ=pwZ)
g = np.minimum(gX, gZ)
isX = np.abs(F - 0.25) < 1e-6; isZ = F < 1e-6; isY = np.abs(F - 0.75) < 1e-6; good = F > 1 - 1e-6
print('rows %d: F=1 %d, Xbar %d, Zbar %d, Ybar %d, other %d' % (len(F), good.sum(), isX.sum(), isZ.sum(), isY.sum(), (~good & ~isX & ~isZ & ~isY).sum()))
for c in (0, 20, 40, 50, 60, 70, 80, 90, 100, 110):
    a = g >= c
    print('cut %3d: rows %6d, Xbar %5d, Zbar %4d, sum(1-F) %8.1f, mean pwX of Xbar rows %.2e' % (c, a.sum(), (a & isX).sum(), (a & isZ).sum(), (1 - F[a]).sum(), pwX[a & isX].mean() if (a & isX).any() else float('nan')))
