"""Build the memory-mapped slice tables of one s2qj point in a tables folder (agent R4S, round 4).
    python r4tables.py <pir> <q> <tables_dir>"""
import os
import sys
import time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r4env  # noqa: E402,F401
import mtables  # noqa: E402,F401
from post.bbpass import BBPass  # noqa: E402

pir, q, tdir = sys.argv[1], float(sys.argv[2]), sys.argv[3]
os.makedirs(tdir, exist_ok=True)
os.environ['R3S_TABLE_DIR'] = tdir
t0 = time.time()
BBPass(pir, lam_q=q, verbose=False, table_dir=tdir)
print('tables of %s q %g ready in %s (%.0fs)' % (os.path.basename(pir), q, tdir, time.time() - t0), flush=True)
