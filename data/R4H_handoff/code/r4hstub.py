"""R4H laptop stub: wait for code/GO (up to 2.5 h), then run the hand-off chunks of one point in order.
    python r4hstub.py <pir> <q> <tables_dir> <out_dir> <stem>:<seed> [<stem>:<seed> ...] [--extra run_r4h args]
Each chunk runs code/hoz/run_r4h.py in a subprocess (skipped if its output exists); log next to the output.  If a
chunk fails, the stub waits up to 45 min for code/RETRY (written after a fix) and runs that chunk once more."""
import os, sys, time, subprocess
HERE = os.path.dirname(os.path.abspath(__file__))
go = os.path.join(HERE, 'GO')
t0 = time.time()
while not os.path.exists(go):
    if time.time() - t0 > 9000:
        raise SystemExit('R4H stub: GO never appeared')
    time.sleep(30)
pir, q, tdir, outd = sys.argv[1:5]
os.makedirs(tdir, exist_ok=True); os.makedirs(outd, exist_ok=True)
extra = [a for a in sys.argv[5:] if a.startswith('--')]
specs = [a for a in sys.argv[5:] if not a.startswith('--')]


def run_one(stem, seed):
    name = '%s.h%s' % (os.path.basename(stem), seed)
    out = os.path.join(outd, name + '.npz')
    if os.path.exists(out):
        print('exists', out, flush=True)
        return 0
    log = os.path.join(outd, name + '.log')
    t1 = time.time()
    with open(log, 'a', encoding='utf-8') as L:
        r = subprocess.run([sys.executable, os.path.join(HERE, 'hoz', 'run_r4h.py'), pir, stem, out, seed, q, tdir,
                            '--circ', os.path.join(outd, 'circ_' + name)] + extra,
                           stdout=L, stderr=subprocess.STDOUT, cwd=os.getcwd())
    with open(log, 'a', encoding='utf-8') as L:
        L.write('exit %d, %.0fs\n' % (r.returncode, time.time() - t1))
    print('%s: exit %d in %.0fs' % (name, r.returncode, time.time() - t1), flush=True)
    return r.returncode


fails = 0
for spec in specs:
    stem, seed = spec.rsplit(':', 1)
    rc = run_one(stem, seed)
    if rc != 0:
        retry = os.path.join(HERE, 'RETRY')
        t2 = time.time()
        while not os.path.exists(retry) and time.time() - t2 < 2700:
            time.sleep(30)
        if os.path.exists(retry):
            rc = run_one(stem, seed)
    fails += rc != 0
sys.exit(1 if fails else 0)
