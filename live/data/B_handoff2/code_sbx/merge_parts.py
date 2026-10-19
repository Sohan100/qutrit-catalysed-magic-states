"""Merge the --part outputs of run_joint.py (agent B_handoff2): python merge_parts.py <out.npz> <part0.npz> ..."""
import sys
import numpy as np
out, parts = sys.argv[1], sys.argv[2:]
zs = [np.load(f) for f in parts]
res = {k: zs[0][k].copy() for k in zs[0].files if k != 'part_sel'}
jkeys = ('joint_F', 'joint_pwX', 'joint_pwZ', 'joint_wX', 'joint_wZ', 'joint_predX', 'joint_predZ')
xkeys = ('jx_pwZ', 'jx_wZ', 'jx_predZ', 'jx_F')
for z in zs[1:]:
    sel = z['part_sel']
    for k in jkeys:
        res[k][sel] = z[k][sel]
    m = z['jx_acc0']
    res['jx_acc0'] = res['jx_acc0'] | m
    for k in xkeys:
        res[k][m] = z[k][m]
    for k in ('better_est', 'better_F', 'ps_src', 'cat_ok'):
        assert np.array_equal(np.nan_to_num(res[k], nan=-1), np.nan_to_num(z[k], nan=-1)), k
# shots outside every part keep joint_F nan (label check passed but not decoded): count them
sel_all = np.concatenate([z['part_sel'] for z in zs])
res['decoded'] = np.zeros(len(res['idx']), bool); res['decoded'][sel_all] = True
nd = int((res['joint_acc0'] & ~res['decoded']).sum())
# joint_F for the label-check shots of a part was computed only on its slice (others have the placeholder decode)
F = res['joint_F'].copy(); F[~res['decoded']] = np.nan; res['joint_F'] = F
res['joint_acc0'] = res['joint_acc0'] & res['decoded']
print('merged %d parts: %d shots, label-check pass %d, decoded %d, missing %d' % (len(zs), len(res['idx']), int(res['joint_acc0'].sum()), int(res['decoded'].sum()), nd))
np.savez(out, **res)
