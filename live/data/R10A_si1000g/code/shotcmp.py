"""R10A2: per-shot comparison of two growth runs on the same pass chunk: the confident failures of A, and their fate in B.
    python3 shotcmp.py <dirA> <dirB> <stem basename> [min score dB]"""
import sys, glob
import numpy as np
INF = 1e300; LN10 = np.log(10.0)
def wdec(W):
    W = np.where(np.isfinite(W), W, INF); pred = (W[:, 1] < W[:, 0]).astype(np.uint8); lo, hi = W.min(1), W.max(1)
    return pred, np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
def arm(f, pre='p_'):
    g = np.load(f)
    WpZ, WtZ = g[pre + 'WpZ'], g[pre + 'WtZ']; pZp, _ = wdec(WpZ)
    pZm, gZm = wdec(np.minimum(np.where(np.isfinite(WpZ), WpZ, INF), np.where(np.isfinite(WtZ), WtZ, INF)))
    F = np.where(pZm == pZp, g[pre + 'F'], g[pre + 'FZt'])
    return dict(sc=np.minimum(g[pre + 'gX'], gZm), bad=1 - F, idx=g[pre + 'idx'], gX=g[pre + 'gX'], gZ=gZm)
A, B, stem = sys.argv[1], sys.argv[2], sys.argv[3]
mn = float(sys.argv[4]) if len(sys.argv) > 4 else 30
for pre in ('p_', 'r_'):
    a = arm('%s/%s.r2iG.npz' % (A, stem), pre); b = arm('%s/%s.r2iG.npz' % (B, stem), pre)
    assert np.array_equal(a['idx'], b['idx'])
    for i in np.flatnonzero((a['bad'] > 1e-6) & (a['sc'] >= mn)):
        print('%s A fail %s%d sc %.1f (gX %.1f gZ %.1f) -> B bad %.2f sc %.1f (gX %.1f gZ %.1f)' % (stem[-7:], pre, i, a['sc'][i], a['gX'][i], a['gZ'][i], b['bad'][i], b['sc'][i], b['gX'][i], b['gZ'][i]))
    for i in np.flatnonzero((b['bad'] > 1e-6) & (b['sc'] >= mn)):
        print('%s B fail %s%d sc %.1f (gX %.1f gZ %.1f) <- A bad %.2f sc %.1f' % (stem[-7:], pre, i, b['sc'][i], b['gX'][i], b['gZ'][i], a['bad'][i], a['sc'][i]))
