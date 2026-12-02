"""R12R2: failure density of RC rows against other production rows (grow:ZM+C score with the RC cap), finished chunks.
    python3 rcdens.py <run dir> <noise> [stem filter]"""
import sys, os, glob
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/R11Y_yield/code/stack10'); sys.path.insert(0, '@QCAT_ROOT@/studies/R11Y_yield/code')
import r2i_table as T
W, noise = sys.argv[1], sys.argv[2]; filt = sys.argv[3] if len(sys.argv) > 3 else ''
A = []; S = []; B = []
for g in sorted(glob.glob(W.rstrip('/') + 'f/*.r2iG.npz')):
    st = os.path.basename(g)[:-9]
    if filt not in st or not os.path.exists(os.path.join(W, st + '.rcest.npz')):
        continue
    r = T.load_chunk({'tag': os.path.join(W, st), 'out': g[:-9]}, noise)
    if 'grow_prod' not in r:
        continue
    z = np.load(os.path.join(W, st + '.rcest.npz')); e = z['est']
    gc = np.where(e > 0, -10 * np.log10(np.maximum(e, 1e-300)), 999.0)
    A.append(z['act']); S.append(np.minimum(r['grow_prod']['k1'], gc)); B.append(r['grow_prod']['bad1'])
A = np.concatenate(A); S = np.concatenate(S); B = np.concatenate(B) > 1e-6
print('production rows %d, RC rows %d (%.2f%%)' % (len(A), A.sum(), 100 * A.mean()))
for t in (30, 40, 50):
    m = S >= t
    print('>= %d dB: RC rows %d fails %d (%.1e per row) | other rows %d fails %d (%.1e per row)' % (
        t, (m & A).sum(), (m & A & B).sum(), (m & A & B).sum() / max((m & A).sum(), 1), (m & ~A).sum(), (m & ~A & B).sum(),
        (m & ~A & B).sum() / max((m & ~A).sum(), 1)))
