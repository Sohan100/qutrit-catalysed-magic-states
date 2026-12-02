"""(a) The old production decoder of set 2 on a regenerated chunk: post/bbpass.py with the settings of
root/tmp/claude-0/scratch/c25/runjob.sh (q from Q_OF_P, check 0.002, all OK rows, skip_w 30 nats), slice tables in
data/BB/soft2/tables.  Writes out/<tag>.jsonl.bb6.npz with the bbpass keys plus n_total and the decode time.
    python run_prod.py <noise> <p> <seed> [cap]
cap: decode only the attempts with shot index s < cap (the production decoder takes about 0.5 s per OK shot at
1e-3); n_total is then cap, and the decoded rows are the first OK rows of the chunk (rows are in shot order).
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *  # noqa
from post.bbpass import BBPass  # noqa

noise, p, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
cap = int(sys.argv[4]) if len(sys.argv) > 4 else 0
tag = chunk_tag('s2k', noise, p, seed)
out = '%s/%s.jsonl.bb6.npz' % (OUT, tag)
if os.path.exists(out):
    sys.exit(0)
N = n_total(tag)
src = '%s/%s.jsonl' % (OUT, tag)
if cap and cap < N:
    src2 = '%s/%s.cap%d.jsonl' % (OUT, tag, cap)
    with open(src) as fi, open(src2, 'w') as fo:
        for line in fi:
            if json.loads(line)['s'] < cap:
                fo.write(line)
    src, N = src2, cap
t0 = time.time()
P = BBPass(pir_path('s2k', noise, p), lam_q=q_for(p), table_dir=SOFT2 + '/tables', verbose=False)
t1 = time.time()
r = P.run(src, check=0.002, seed=7, limit=None, masked=False, skip_w=30.0)
t2 = time.time()
F = r['F']
print('%s: N %d, OK %d (%.4f), init %.0fs, decode %.0fs (%.2f ms/shot), Xbar %d Zbar %d' % (
    tag, N, r['n_ok'], r['n_ok'] / N, t1 - t0, t2 - t1, 1e3 * (t2 - t1) / max(1, len(F)),
    (np.abs(F - 0.25) < 1e-6).sum(), (F < 1e-6).sum()), flush=True)
print('stats', {k: v for k, v in P.stats.items() if k != 'check_logpw'}, flush=True)
np.savez(out, **{k: v for k, v in r.items() if isinstance(v, np.ndarray)}, n_ok=r['n_ok'], n_rows=r['n_rows'],
         n_total=N, cap=cap, t_init=t1 - t0, t_dec=t2 - t1)
if src.endswith('.cap%d.jsonl' % cap):
    os.remove(src)
