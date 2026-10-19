# merge half-chunk candidate outputs (same file, row slices) into one candidate npz
import sys, numpy as np
out, parts = sys.argv[1], sys.argv[2:]
zs = [np.load(p) for p in parts]
res = {k: zs[0][k] for k in ('n_rows', 'n_ok', 'n_total', 'idx_ok', 's')}
keys = [k for k in zs[0].files if k not in res and k not in ('offset', 'hi')]
for k in keys:
    arrs = [z[k] for z in zs if k in z.files]
    res[k] = np.concatenate(arrs) if arrs else np.zeros(0)
o = np.argsort(res['idx_rec'])
for k in keys:
    if len(res[k]) == len(o):
        res[k] = res[k][o]
assert len(np.unique(res['idx_rec'])) == len(res['idx_rec'])
np.savez(out, **res)
print('merged', out, len(res['idx_rec']))
