"""R10A2: growth-arm curves under alternative legit scores, from stored r2iG/r2iC/q files.
    python3 altscore.py <growth dir> <pass dir>
Scores (lower = worse, cut keeps the largest): ZM = min(gX, gZM) (adopted), MIN3 = min(gX, gZp, gZt)."""
import sys, glob, os, json
import numpy as np
INF = 1e300; LN10 = np.log(10.0)
def wdec(W):
    W = np.where(np.isfinite(W), W, INF); pred = (W[:, 1] < W[:, 0]).astype(np.uint8); lo, hi = W.min(1), W.max(1)
    return pred, np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
gd, pdir = sys.argv[1], sys.argv[2]
S = {'ZM': [], 'MIN3': []}; BAD = []; N = 0
for f in sorted(glob.glob(gd + '/*.r2iG.npz')):
    st = os.path.basename(f)[:-9]; g = np.load(f); c = np.load(pdir + '/' + st + '.r2iC.npz')
    N += int(json.load(open(pdir + '/' + st + '.engine.json'))['agg']['shots'])
    for pre in ('p_', 'r_'):
        WpZ, WtZ = g[pre + 'WpZ'], g[pre + 'WtZ']; pZp, gp = wdec(WpZ); pZt, gt = wdec(WtZ)
        pZm, gZm = wdec(np.minimum(np.where(np.isfinite(WpZ), WpZ, INF), np.where(np.isfinite(WtZ), WtZ, INF)))
        F = np.where(pZm == pZp, g[pre + 'F'], g[pre + 'FZt'])
        extra = 999.0
        if pre == 'r_':
            ec = c['est_cat']; extra = np.where(ec > 0, -10 * np.log10(np.maximum(ec, 1e-300)), 999.0)
        S['ZM'].append(np.minimum(np.minimum(g[pre + 'gX'], gZm), extra))
        S['MIN3'].append(np.minimum(np.minimum(np.minimum(g[pre + 'gX'], gp), gt), extra))
        BAD.append(1 - F)
bad = np.concatenate(BAD)
for k, v in S.items():
    s = np.concatenate(v); o = np.argsort(-s, kind='stable'); b = bad[o] > 1e-6; cb = np.cumsum(b); n = np.arange(1, len(s) + 1)
    row = []
    for y in (0.25, 0.3, 0.35, 0.38, 0.4, 0.42):
        m = int(y * N)
        if m <= len(s):
            row.append('Y%.2f:k%d' % (y, cb[m - 1]))
    print('%-5s N %d acc %d | %s' % (k, N, len(s), ' '.join(row)))
