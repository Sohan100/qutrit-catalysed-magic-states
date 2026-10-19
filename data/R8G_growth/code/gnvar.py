# X-sector failures vs the number of hand-over variants evaluated (agent R8G).
import sys, glob, numpy as np
INF = 1e300; LN10 = np.log(10.0)
cal = lambda g: 1 / (1 + 10 ** (np.asarray(g, float) / 10))
NV = []; GX = []; BX = []; NFG = []
for g in sorted(glob.glob(sys.argv[1] + '/*.g3m.npz')):
    z = np.load(g)
    W = np.where(np.isfinite(z['WpZ']), z['WpZ'], INF); Wt = np.where(np.isfinite(z['WtZ']), z['WtZ'], INF)
    pZp = (W[:, 1] < W[:, 0]); pZt = (Wt[:, 1] < Wt[:, 0]); Wm = np.minimum(W, Wt); pZm = (Wm[:, 1] < Wm[:, 0])
    F = np.where(pZm == pZp, z['F'], z['FZt'])
    xe = np.isclose(1 - F, 0.75, atol=1e-3) | np.isclose(1 - F, 0.25, atol=1e-3)
    NV.append(z['nvarX']); GX.append(z['gX']); BX.append(xe); NFG.append(z['nfg'])
NV = np.concatenate(NV); GX = np.concatenate(GX); BX = np.concatenate(BX); NFG = np.concatenate(NFG)
for lo in (30, 40, 50):
    m = GX >= lo
    print('gX >= %d: shots %d, X fails %d, pred %.3f' % (lo, m.sum(), BX[m].sum(), 0.75 * cal(GX[m]).sum()))
    for v in (1, 2, 4, 8, 16, 32, 64):
        mm = m & (NV == v)
        print('   nvar %2d: shots %7d (%.3f), X fails %d, pred %.3f, mean nfg %.1f' % (v, mm.sum(), mm.mean() / max(m.mean(), 1e-12), BX[mm].sum(), 0.75 * cal(GX[mm]).sum(), NFG[mm].mean() if mm.any() else 0))
