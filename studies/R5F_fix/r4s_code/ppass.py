"""Production pass decode of a set-2 chunk (post/bbpass.py main with 'bb6 0.002 0 ok 30', same settings), tables
memory-mapped (mtables.py), agent R3S.
    python ppass.py <pir> <shots.jsonl> <n_total> <q> <out.npz> <tables_dir>"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); import r4env  # noqa: E402,F401  (protosim tree on the cloud or the laptop)
sys.path.insert(0, HERE)
import numpy as np
import mtables  # noqa: F401
from post.bbpass import BBPass
pir, shots, n_total, q, out, tdir = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5], sys.argv[6]
t0 = time.time()
P = BBPass(pir, lam_q=q, verbose=False, table_dir=tdir)
t1 = time.time()
r = P.run(shots, check=0.002, limit=None, masked=False, skip_w=30.0)
F = r['F']
print('init %.0fs; shots %d, OK %d (%.4f); failures %d (%.0fs)' % (t1 - t0, n_total, r['n_ok'], r['n_ok'] / n_total,
                                                                  int((F < 1 - 1e-6).sum()), time.time() - t0), flush=True)
np.savez(out, **{k: v for k, v in r.items() if isinstance(v, np.ndarray)}, n_ok=r['n_ok'], n_rows=r['n_rows'],
         n_total=n_total)
