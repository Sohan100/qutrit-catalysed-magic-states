"""R5H laptop stub: run the hand-off chunks of one point in order with code/hoz/run_r5h.py (agent R5H).
    python r5hstub.py <pir> <q> <tables_dir> <out_dir> <r> <stem>:<seed>[:<a0>:<a1>] [...]
Each chunk runs in a subprocess, skipped if its output exists, log next to the output.  A failed chunk is retried once
after code/RETRY appears (waits up to 45 min)."""
import os, sys, time, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
pir, q, tdir, outd, r = sys.argv[1:6]
os.makedirs(tdir, exist_ok=True); os.makedirs(outd, exist_ok=True)
specs = [x for x in sys.argv[6:] if not x.startswith('--')]
UC = '--uc' in sys.argv[6:]
tagr = r + ('uc' if UC else '')


def run_one(spec):
    parts = spec.split(':')
    if len(parts) >= 4 and parts[-1].isdigit() and parts[-2].isdigit() and parts[-3].isdigit():
        stem, seed, a0, a1 = ':'.join(parts[:-3]), parts[-3], parts[-2], parts[-1]
        win = ['--window', '%s:%s' % (a0, a1)]
        name = '%s.w%s_%s.r%s.h%s' % (os.path.basename(stem), a0, a1, tagr, seed)
    else:
        stem, seed = spec.rsplit(':', 1)
        win = []
        name = '%s.r%s.h%s' % (os.path.basename(stem), tagr, seed)
    out = os.path.join(outd, name + '.npz')
    if os.path.exists(out):
        print('exists', out, flush=True)
        return 0
    log = os.path.join(outd, name + '.log')
    t1 = time.time()
    with open(log, 'a', encoding='utf-8') as L:
        rc = subprocess.run([sys.executable, os.path.join(HERE, 'hoz', 'run_r5h.py'), pir, stem, out, seed, q, tdir,
                             '--r', r, '--circ', os.path.join(outd, 'circ_' + name)] + win + (['--uc'] if UC else []),
                            stdout=L, stderr=subprocess.STDOUT, cwd=os.getcwd()).returncode
    with open(log, 'a', encoding='utf-8') as L:
        L.write('exit %d, %.0fs\n' % (rc, time.time() - t1))
    print('%s: exit %d in %.0fs' % (name, rc, time.time() - t1), flush=True)
    return rc


fails = 0
for spec in specs:
    rc = run_one(spec)
    if rc != 0:
        retry = os.path.join(HERE, 'RETRY')
        t2 = time.time()
        while not os.path.exists(retry) and time.time() - t2 < 2700:
            time.sleep(30)
        if os.path.exists(retry):
            rc = run_one(spec)
    fails += rc != 0
sys.exit(1 if fails else 0)
