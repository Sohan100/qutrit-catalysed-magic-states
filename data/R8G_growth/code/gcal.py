# Calibration of the growth gaps (agent R8G): observed failures vs sum of 1/(1+10^(g/10)) per gap bin, X and ZM sectors.
import sys, glob, json, os
import numpy as np
INF = 1e300; LN10 = np.log(10.0)
def wdec(W):
    W = np.where(np.isfinite(W), W, INF)
    pred = (W[:, 1] < W[:, 0]).astype(np.uint8)
    lo, hi = W.min(axis=1), W.max(axis=1)
    gap = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
    return pred, gap
d = sys.argv[1]
GX = []; FX = []; GZ = []; FZ = []; KEY = []; BAD = []
for g in sorted(glob.glob(d + '/*.g3m.npz')):
    z = np.load(g)
    pZp, _ = wdec(z['WpZ']); pZt, _ = wdec(z['WtZ'])
    pZm, gZm = wdec(np.minimum(np.where(np.isfinite(z['WpZ']), z['WpZ'], INF), np.where(np.isfinite(z['WtZ']), z['WtZ'], INF)))
    F = z['F']; FZt = z['FZt']
    FZm = np.where(pZm == pZp, F, FZt)
    # sector errors: X error iff aX != true X class; we know F: 1-F = .75 -> X error only, 1 -> Z only, .25*?:
    bad = 1 - FZm
    xerr = np.isclose(bad, 0.75, atol=1e-3) | np.isclose(bad, 0.25, atol=1e-3)   # crude: X-type logical flips
    zerr = (bad > 1e-6) & ~xerr
    GX.append(z['gX']); FX.append(xerr); GZ.append(gZm); FZ.append(zerr); KEY.append(np.minimum(z['gX'], gZm)); BAD.append(bad)
GX = np.concatenate(GX); FX = np.concatenate(FX); GZ = np.concatenate(GZ); FZ = np.concatenate(FZ); KEY = np.concatenate(KEY); BAD = np.concatenate(BAD)
cal = lambda g: 1 / (1 + 10 ** (g / 10))
print('shots', len(GX), 'bad values', np.unique(np.round(BAD[BAD > 1e-6], 3), return_counts=True))
print(' bin(dB)  |   X: n  obs  pred  |  Z: n obs pred')
for lo, hi in ((0, 10), (10, 20), (20, 30), (30, 40), (40, 50), (50, 60), (60, 70), (70, 80), (80, 90), (90, 100), (100, 1e9)):
    mx = (GX >= lo) & (GX < hi); mz = (GZ >= lo) & (GZ < hi)
    print('%4d-%4d | %7d %4d %8.3f | %7d %4d %8.3f' % (lo, min(hi, 999), mx.sum(), FX[mx].sum(), cal(GX[mx]).sum(), mz.sum(), FZ[mz].sum(), cal(GZ[mz]).sum()))
