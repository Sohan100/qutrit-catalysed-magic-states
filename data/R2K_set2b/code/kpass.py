"""Production pass decode of a set-2 chunk (post/bbpass.py main with 'bb6 0.002 0 ok 30'), with the decoder tables in a
given folder as memory-mapped .npy files (agent R2K).
    python kpass.py <pir> <shots.jsonl[.gz]> <n_total> <q> <out.npz> <tables_dir>"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (os.environ.get('PROTOSIM'), '@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim', os.getcwd()):
    if _p and os.path.isdir(os.path.join(_p, 'post')):
        sys.path.insert(0, _p); break
sys.path.insert(0, HERE)
import numpy as np
import ktables  # noqa: F401
from post.bbpass import BBPass
pir, shots, n_total, q, out, tdir = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5], sys.argv[6]
os.makedirs(tdir, exist_ok=True)
t0 = time.time()
P = BBPass(pir, lam_q=q, verbose=False, table_dir=tdir)
t1 = time.time()
r = P.run(shots, check=0.002, limit=None, masked=False, skip_w=30.0)
F = r['F']
print('init %.0fs; shots %d, OK %d (%.4f); failures %d (%.0fs)' % (t1 - t0, n_total, r['n_ok'], r['n_ok'] / n_total,
                                                                  int((F < 1 - 1e-6).sum()), time.time() - t0), flush=True)
np.savez(out, **{k: v for k, v in r.items() if isinstance(v, np.ndarray)}, n_ok=r['n_ok'], n_rows=r['n_rows'],
         n_total=n_total)
