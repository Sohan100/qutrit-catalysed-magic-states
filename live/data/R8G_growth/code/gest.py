# Yield and the growth decoder's own estimate per state at growth-key cuts (agent R8G), campaign g3m npz (ZM rule).
import sys, glob, json, numpy as np
INF = 1e300; LN10 = np.log(10)
cal = lambda g: 1 / (1 + 10 ** (np.asarray(g, float) / 10))
nt = 0; GX = []; GZ = []; BAD = []
for g in sorted(glob.glob(sys.argv[1] + '/*.g3m.npz')):
    st = g[:-8]
    z = np.load(g); nt += int(json.load(open(st + '.engine.json'))['agg']['shots'])
    W = np.where(np.isfinite(z['WpZ']), z['WpZ'], INF); Wt = np.where(np.isfinite(z['WtZ']), z['WtZ'], INF)
    Wm = np.minimum(W, Wt); pZp = W[:, 1] < W[:, 0]; pZm = Wm[:, 1] < Wm[:, 0]
    lo, hi = Wm.min(axis=1), Wm.max(axis=1); gZm = np.where(lo >= INF / 2, 0, np.where(hi >= INF / 2, 999, (hi - lo) * 10 / LN10))
    F = np.where(pZm == pZp, z['F'], z['FZt'])
    GX.append(z['gX']); GZ.append(gZm); BAD.append(1 - F)
GX = np.concatenate(GX); GZ = np.concatenate(GZ); BAD = np.concatenate(BAD); key = np.minimum(GX, GZ)
print('attempts %d growth shots %d' % (nt, len(GX)))
for c in (40, 60, 70, 80, 90, 100, 110, 120, 130, 140, 150):
    m = key >= c; n = m.sum()
    if not n: continue
    k = int((BAD[m] > 1e-6).sum())
    print('key>=%3d Y %.4f n %7d k %d | est/state X %.2e Z %.2e | gX>=c share %.3f' % (c, n / nt, n, k, (0.75 * cal(GX[m])).sum() / n, cal(GZ[m]).sum() / n, (GX >= c).mean()))
