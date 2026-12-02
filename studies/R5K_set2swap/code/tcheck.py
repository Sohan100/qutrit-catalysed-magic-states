"""Quick check of hand-off npz files (agent R5K): fields, n_total, r, rules K0 and K1 at W 20 (summ_r5h)."""
import os, sys, json
import numpy as np
for c in ('@QCAT_ROOT@/studies/R5H_handoff2/code3', os.path.expanduser('~/mnt/qcat/studies/R5H_handoff2/code3')):
    if os.path.isdir(c):
        sys.path.insert(0, c); D = os.path.dirname(os.path.dirname(c))
import summ_r5h as SR
nz = sys.argv[1]
for f in sys.argv[2:]:
    z = np.load(f)
    need = ('cat_res', 'x_ncat', 'x_c0', 'joint_predX', 'F_jz', 'z_dec', 'idx', 'shot', 'n_total', 'r', 'V_main_full_ticks', 'V_cat_ticks', 'TPR')
    miss = [k for k in need if k not in z.files]
    o, nt, vh, fs, rr = SR.load([f])
    R, frac = SR.rules(o, 20.0, SR.safe_set(D + '/R4H_handoff/code/full_safe_pairs_%s.json' % nz, fs))
    s = []
    for k in ('K0', 'K1'):
        e, b = R[k]; a = np.isfinite(e)
        s.append('%s acc %d (Y %.4f) fail %d max est %.2g' % (k, a.sum(), a.sum() / nt, int((a & (b > 1e-6)).sum()), float(e[a].max()) if a.any() else 0))
    print(os.path.basename(f), 'n_total', nt, 'r', rr, 'pass-OK', len(o['shot']), 'missing', miss, '|', '; '.join(s),
          '| frac', {k: round(v, 3) for k, v in frac.items() if v is not None}, '| t_total %.0f' % float(z['t_total']))
