"""R12R2: C-recovered rows by est_cat band: rows and failures (grow:ZM+C), across chunks.
    python3 cband.py <run dir> <growth dir or same> [glob]"""
import sys, numpy as np, glob, os
sys.path.insert(0, '@QCAT_ROOT@/studies/R11Y_yield/code/stack10'); sys.path.insert(0, '@QCAT_ROOT@/studies/R11Y_yield/code')
import r2i_table as T
W, G = sys.argv[1], sys.argv[2]; pat = sys.argv[3] if len(sys.argv) > 3 else '*'
E = []; B = []; K = []; n = 0
for g in sorted(glob.glob(os.path.join(G, pat + '.r2iG.npz'))):
    st = os.path.basename(g)[:-9]
    try:
        r = T.load_chunk({'tag': os.path.join(W, st), 'out': os.path.join(G, st)}, 'SD6')
    except Exception as e:
        continue
    if 'grow_rec' not in r:
        continue
    E.append(r['pass_rec']['est_cat']); B.append(r['grow_rec']['bad1']); K.append(r['grow_rec']['k1']); n += r['n_total']
E = np.concatenate(E); B = np.concatenate(B); K = np.concatenate(K)
print('attempts', n, 'C rows', len(E), 'fails', int((B > 1e-6).sum()))
for lo, hi in ((0, 1e-5), (1e-5, 1e-4), (1e-4, 1e-3), (1e-3, 3e-3), (3e-3, 5e-3), (5e-3, 6e-3), (6e-3, 7e-3), (7e-3, 1e-2), (1e-2, 1)):
    m = (E >= lo) & (E < hi)
    print('est [%.0e, %.0e): rows %6d  fails %3d  sum(1-F) %.1f  sum est %.1f  growth score median %.1f' % (
        lo, hi, m.sum(), (B[m] > 1e-6).sum(), B[m].sum(), E[m].sum(), np.median(K[m]) if m.any() else 0))
