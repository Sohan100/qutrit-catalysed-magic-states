"""R4V: run one python script in a subprocess and never fail the worker job, so the next steps of the job still run.
Skips the call when <log>.ok exists. Writes <log>.ok or <log>.err with the return code and the run time.
    python wrap.py <log> <script.py> [args ...]"""
import os, subprocess, sys, time
log = sys.argv[1]
if os.path.exists(log + '.ok'):
    sys.exit(0)
t0 = time.time()
env = dict(os.environ)
for v in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
    env.setdefault(v, '1')
with open(log, 'w', encoding='utf-8') as L:
    r = subprocess.run([sys.executable] + sys.argv[2:], stdout=L, stderr=subprocess.STDOUT, env=env)
with open(log + ('.ok' if r.returncode == 0 else '.err'), 'w') as f:
    f.write('rc %d %.0f s %s\n' % (r.returncode, time.time() - t0, time.strftime('%Y-%m-%d %H:%M:%S')))
sys.exit(0)
