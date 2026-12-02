# List growth failures of campaign chunks (agent R8G): key = min(gX, gZM), pass est, pass-alone F0.
import sys, glob, json, os
import numpy as np
INF = 1e300; LN10 = np.log(10.0)
def wdec(W):
    W = np.where(np.isfinite(W), W, INF)
    pred = (W[:, 1] < W[:, 0]).astype(np.uint8)
    lo, hi = W.min(axis=1), W.max(axis=1)
    gap = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
    return pred, gap
def zm(WpZ, WtZ, F, FZt):
    pZp, _ = wdec(WpZ); pZt, _ = wdec(WtZ)
    pZm, gZm = wdec(np.minimum(np.where(np.isfinite(WpZ), WpZ, INF), np.where(np.isfinite(WtZ), WtZ, INF)))
    FZm = np.where(pZm == pZp, F, np.where(pZm == pZt, FZt, np.nan))
    return gZm, FZm
d = sys.argv[1]; thr = float(sys.argv[2])
nt = 0; nacc = 0; keys = []; fails = []
for g in sorted(glob.glob(d + '/*.g3m.npz')):
    st = g[:-len('.g3m.npz')]
    try:
        z = np.load(g)
        n = int(json.load(open(st + '.engine.json'))['agg']['shots'])
    except Exception as e:
        continue
    nt += n
    q = np.load(sorted(glob.glob(st + '.jsonl.q*.npz'))[0])
    est = 0.75 * q['pwX'] + q['pwZ']
    F = z['F']; gZm, FZm = zm(z['WpZ'], z['WtZ'], F, z['FZt'])
    key = np.minimum(z['gX'], gZm)
    idx = z['idx']
    nacc += len(F); keys.append(key)
    S = len(F)
    bad = np.flatnonzero((1 - FZm > 1e-6) & (key >= thr))
    for i in bad:
        fails.append((float(key[i]), float(z['gX'][i]), float(gZm[i]), float(est[i]), float(1 - FZm[i]), float(1 - q['F'][i]), os.path.basename(st), int(idx[i])))
keys = np.concatenate(keys)
print('chunks attempts %d growth shots %d' % (nt, nacc))
for c in (40, 50, 60, 70, 80, 90, 100, 120, 150):
    print('  key>=%d: Y %.4f' % (c, (keys >= c).sum() / nt))
fails.sort(reverse=True)
print('failures with key >= %g: %d' % (thr, len(fails)))
for f in fails[:40]:
    print('  key %.1f gX %.1f gZm %.1f | pass est %.1e | 1-F %.3f | pass-alone 1-F0 %.3f | %s row %d' % f)
