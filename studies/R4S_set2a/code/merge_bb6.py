"""Merge production pass decodes (ppass.py npz) of consecutive row ranges of one chunk (agent R3S).
    python3 merge_bb6.py <out.npz> <n_total> <a.npz>:<row offset> [<b.npz>:<row offset> ...]"""
import sys
import numpy as np
out, n_total = sys.argv[1], int(sys.argv[2])
parts = []
for arg in sys.argv[3:]:
    f, off = arg.rsplit(':', 1)
    z = dict(np.load(f))
    z['idx'] = z['idx'] + int(off)
    parts.append(z)
res = {}
n = len(parts[0]['idx'])
for k, v in parts[0].items():
    if np.ndim(v) >= 1 and len(v) == n:
        res[k] = np.concatenate([p[k] for p in parts])
res['n_ok'] = sum(int(p['n_ok']) for p in parts)
res['n_rows'] = sum(int(p['n_rows']) for p in parts)
res['n_total'] = n_total
assert (np.diff(res['idx']) > 0).all()
np.savez(out, **res)
print('merged production decodes: %d OK shots of %d rows' % (res['n_ok'], res['n_rows']))
