# full analysis: tl2s policy, X sector LiftGap2 (marked windows, witness constraints), Z sector LiftGap2;
# min-weight gaps for the cut, multiplicity-aware soft posterior for the error estimate; failures by fidelity class
import sys, json, math, time, numpy as np
sys.path.insert(0, '.')
from post.soft import SoftAnalyzer
from post.liftgap import LiftGap2
path, shots_file, n_total = sys.argv[1], sys.argv[2], int(sys.argv[3])
rejw = sys.argv[4] if len(sys.argv) > 4 else 'layers'
LAMQ = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-6
TAG = sys.argv[6] if len(sys.argv) > 6 else 't60q'
t0 = time.time()
A = SoftAnalyzer(path, policy='tl2s', rejw=rejw, xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
mX, mZ = A.m['X'], A.m['Z']
lgX = mX.ilp
lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
zx = np.zeros(lgX.nr + 1, dtype=np.uint8); w0, w1 = lgX.soft_weights(zx); PX = w1 / (w0 + w1)
zz = np.zeros(lgZ.nr + 1, dtype=np.uint8); v0, v1 = lgZ.soft_weights(zz); PZ = v1 / (v0 + v1)
print('X: %s min logical %.1f dB, floor %.3g (S %s)' % (lgX.notes, lgX.min_logical_db(), PX, np.array2string(lgX.S, precision=3)))
print('Z: min logical %.1f dB, floor %.3g' % (lgZ.min_logical_db(), PZ))
sh = A.load(shots_file); ok = sh['ok']; idx = np.flatnonzero(ok)
dec = A.decode(sh, only=ok)
sX = mX.syndromes(sh['D'][idx]); sZ = mZ.syndromes(sh['D'][idx])
_, pwX = lgX.soft_decode(sX)
_, pwZ = lgZ.soft_decode(sZ)
pZl, gZl = lgZ.decode(sZ)
F = dec['F'][idx]; gX = dec['gX'][idx]; gZm = dec['gZ'][idx]
print('Z sector: matching vs lift gap |diff|>0.01 dB: %d of %d; overflow X %d Z %d' % ((np.abs(gZm - gZl) > 0.01).sum(), len(idx), getattr(lgX, 'n_overflow', 0), getattr(lgZ, 'n_overflow', 0)))
gZ = gZl
gmin = np.minimum(gX, gZ)
isX = np.abs(F - 0.25) < 1e-6; isZ = F < 1e-6; isY = np.abs(F - 0.75) < 1e-6
print('shots %d ps_ok %d (%.4f); failures Xbar %d Zbar %d Ybar %d other %d  (%.0fs)' % (n_total, ok.sum(), ok.sum() / n_total, isX.sum(), isZ.sum(), isY.sum(), ((F < 1 - 1e-6) & ~isX & ~isZ & ~isY).sum(), time.time() - t0))
print('cut | acceptance | obs Xbar / soft X | obs Zbar / soft Z | est infid per accepted shot (0.75 X + Z) | obs infid')
rows = []
for g in (0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120):
    acc = gmin >= g
    n = acc.sum()
    if n == 0:
        continue
    ex, ez = pwX[acc].sum(), pwZ[acc].sum()
    est = (0.75 * ex + ez) / n
    print('%3d | %.5f | %3d %9.3g | %3d %9.3g | %.3g | %.3g' % (g, n / n_total, isX[acc].sum(), ex, isZ[acc].sum(), ez, est, (1 - F[acc]).sum() / n))
    rows.append(dict(cut=g, acc=n / n_total, n=int(n), obsX=int(isX[acc].sum()), softX=float(ex), obsZ=int(isZ[acc].sum()), softZ=float(ez), est=float(est)))
np.savez(shots_file + '.' + TAG + '.npz', gX=gX, gZ=gZ, F=F, pwX=pwX, pwZ=pwZ, idx=idx)
json.dump(dict(rows=rows, PX=float(PX), PZ=float(PZ), minX=float(lgX.min_logical_db()), minZ=float(lgZ.min_logical_db()), notes=lgX.notes), open(shots_file + '.' + TAG + '.json', 'w'))
