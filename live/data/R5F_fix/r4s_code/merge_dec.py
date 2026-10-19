"""Merge two s_dec.py (+ s_w30.py) outputs of disjoint attempt ranges of one chunk (agent R3S).
    python3 merge_dec.py <out.npz> <a.npz> <b.npz>"""
import sys
import numpy as np
out, fa, fb = sys.argv[1:4]
a, b = dict(np.load(fa)), dict(np.load(fb))
assert not set(a['idx_rec'].tolist()) & set(b['idx_rec'].tolist())
n_a = len(a['idx_rec'])
res = {}
for k, v in a.items():
    if k in b and np.ndim(v) >= 1 and len(v) == n_a and len(b[k]) == len(b['idx_rec']):
        res[k] = np.concatenate([v, b[k]])
    else:
        res[k] = v
res['ecut'] = min(float(a['ecut']), float(b['ecut']))
res['nmax'] = max(int(a['nmax']), int(b['nmax']))
np.savez(out, **res)
print('merged %d + %d recovered shots' % (n_a, len(b['idx_rec'])))
