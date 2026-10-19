"""R10A2: confident growth-arm failures of a growth run (dir with r2iG.npz), with the pass (ideal round) status.
    python3 gfails.py <growth dir> <pass dir> [min score dB]"""
import sys, glob, os
import numpy as np
INF = 1e300; LN10 = np.log(10.0)
def wdec(W):
    W = np.where(np.isfinite(W), W, INF); pred = (W[:, 1] < W[:, 0]).astype(np.uint8); lo, hi = W.min(1), W.max(1)
    return pred, np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
gd, pdir = sys.argv[1], sys.argv[2]; mn = float(sys.argv[3]) if len(sys.argv) > 3 else 40
rows = []
for f in sorted(glob.glob(gd + '/*.r2iG.npz')):
    st = os.path.basename(f)[:-9]; g = np.load(f); q = np.load(glob.glob(pdir + '/' + st + '.jsonl.q*.npz')[0])
    c = np.load(pdir + '/' + st + '.r2iC.npz')
    for pre in ('p_', 'r_'):
        WpZ, WtZ = g[pre + 'WpZ'], g[pre + 'WtZ']; pZp, _ = wdec(WpZ)
        pZm, gZm = wdec(np.minimum(np.where(np.isfinite(WpZ), WpZ, INF), np.where(np.isfinite(WtZ), WtZ, INF)))
        F = np.where(pZm == pZp, g[pre + 'F'], g[pre + 'FZt']); sc = np.minimum(g[pre + 'gX'], gZm)
        if pre == 'r_':
            ec = c['est_cat']; sc = np.minimum(sc, np.where(ec > 0, -10 * np.log10(np.maximum(ec, 1e-300)), 999.0))
            Fp, pgZ, pgX = c['F'], c['gZ'], c['gX']
        else:
            Fp, pgZ, pgX = q['F'], q['gZ'], q['gX']
        for i in np.flatnonzero((1 - F > 1e-6) & (sc >= mn)):
            rows.append((sc[i], st[-7:], pre + str(i), 1 - F[i], 1 - Fp[i], pgX[i], pgZ[i], g[pre + 'gX'][i], gZm[i], int(g[pre + 'aX'][i]), int(g[pre + 'has_ex'][i])))
rows.sort(key=lambda r: -r[0])
print('score chunk shot bad_grow bad_pass(ideal) pass_gX pass_gZ grow_gX grow_gZM aX has_ex')
for r in rows:
    print('%5.1f %s %-8s %.2f %.2f %6.1f %6.1f %6.1f %6.1f %d %d' % r)
