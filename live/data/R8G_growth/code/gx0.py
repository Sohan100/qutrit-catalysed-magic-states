# Pass-alone X gap (gX0, ideal final round) of growth X failures vs all growth shots (agent R8G).
import sys, glob, numpy as np
INF = 1e300
GX = []; GX0 = []; BX = []; GZM = []
for g in sorted(glob.glob(sys.argv[1] + '/*.g3m.npz')):
    z = np.load(g)
    W = np.where(np.isfinite(z['WpZ']), z['WpZ'], INF); Wt = np.where(np.isfinite(z['WtZ']), z['WtZ'], INF)
    pZp = (W[:, 1] < W[:, 0]); Wm = np.minimum(W, Wt); pZm = (Wm[:, 1] < Wm[:, 0])
    lo, hi = Wm.min(axis=1), Wm.max(axis=1); gZm = np.where(lo >= INF / 2, 0, np.where(hi >= INF / 2, 999, (hi - lo) * 10 / np.log(10)))
    F = np.where(pZm == pZp, z['F'], z['FZt'])
    xe = np.isclose(1 - F, 0.75, atol=1e-3) | np.isclose(1 - F, 0.25, atol=1e-3)
    GX.append(z['gX']); GX0.append(z['gX0']); BX.append(xe); GZM.append(gZm)
GX = np.concatenate(GX); GX0 = np.concatenate(GX0); BX = np.concatenate(BX); GZM = np.concatenate(GZM)
key = np.minimum(GX, GZM)
f = np.flatnonzero(BX & (GX >= 35))
print('X failures with gX >= 35:', len(f))
for j in f:
    print('  gX %.1f key %.1f pass-alone gX0 %.1f' % (GX[j], key[j], GX0[j]))
for c in (20, 30, 40, 50, 60):
    m = GX >= 40
    print('gX >= 40 and gX0 < %d: shots %d (%.4f of gX>=40), X fails %d | gX0 >= %d: shots %d fails %d' % (
        c, (m & (GX0 < c)).sum(), (m & (GX0 < c)).mean() / m.mean(), (BX & m & (GX0 < c)).sum(), c, (m & (GX0 >= c)).sum(), (BX & m & (GX0 >= c)).sum()))
