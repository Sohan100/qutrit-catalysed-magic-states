"""R12R: failures in RC rows vs other production rows (pass level gaps and growth ZM score) over chunks of a run dir.
    python3 rcrows.py <run dir> <growth dir>"""
import sys, glob, os
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/R11Y_yield/code/stack10')
from r2i_table import zm
W, G = sys.argv[1], sys.argv[2]
nrc = noth = 0; F = []
for f in sorted(glob.glob(W + '/*.rcest.npz')):
    T = f[:-len('.rcest.npz')]; st = os.path.basename(T)
    z = np.load(glob.glob(T + '.jsonl.q*.npz')[0]); r = np.load(f)
    act = r['act']; nrc += act.sum(); noth += (~act).sum()
    gp = os.path.join(G, st + '.r2iG.npz')
    if os.path.exists(gp):
        g = np.load(gp)
        gZm, FZm = zm(g['p_F'], g['p_WpZ'], g['p_WtZ'], g['p_FZt'])
        gc = np.where(r['est'] > 0, -10 * np.log10(np.maximum(r['est'], 1e-300)), 999.0)
        sc = np.minimum(np.minimum(g['p_gX'], gZm), gc); bad = 1 - FZm
        for i in np.flatnonzero(bad > 1e-6):
            if sc[i] > 30:
                F.append((st[-6:], bool(act[i]), round(float(sc[i]), 1), round(float(bad[i]), 2)))
print('RC rows %d, other production rows %d' % (nrc, noth))
print('growth failures above 30 dB (chunk, RC row, score dB, 1-F):')
for x in sorted(F, key=lambda x: -x[2]): print('  ', x)
