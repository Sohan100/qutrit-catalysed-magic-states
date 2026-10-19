# Posterior v5 on pre-extracted slot codes, with a time budget and resume (agent R3P_posterior)
#   python3 rescore5b.py pir codes.npz out.npz [budget_s]
import sys, os, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
from steanepost5 import SteanePost5
pir, cf, out = sys.argv[1:4]
budget = float(sys.argv[4]) if len(sys.argv) > 4 else 1e9
t0 = time.time()
z = np.load(cf)
n = len(z['idx_rec'])
keys = ('est_cat', 'p_span', 'p_shift', 'p_sil')
if os.path.exists(out):
    o = np.load(out); res = {k: o[k].copy() for k in keys}; start = int(o['done'])
else:
    res = {k: np.full(n, np.nan) for k in keys}; start = 0
if start >= n:
    print('complete', n); sys.exit(0)
M = SteanePost5(pir)
M.set_mu({'X': z['mu_X'], 'Z': z['mu_Z']})
k = start
while k < n and time.time() - t0 < budget:
    info, post = M.explain5({'X': z['cX'][k], 'Z': z['cZ'][k]})
    for kk in keys:
        res[kk][k] = info[kk]
    k += 1
np.savez(out + '.tmp.npz', done=k, **res)
os.replace(out + '.tmp.npz', out)
print('done %d of %d (%.0fs)' % (k, n, time.time() - t0))
