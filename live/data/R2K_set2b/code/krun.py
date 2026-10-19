"""R2K laptop/cloud chunk runner (agent R2K).  One held-out set-2b chunk after its engine step:
production pass decode (kpass.py), pass volume (kvol.py), catalyst posterior (k_catpass.py) and, in mode 'ho', the
hand-off with the fixed Z-round order (hoz/run_joint.py: better, joint-X and joint-X+Z1 fields), the final-slice tests
(zslice_tests.py) and the single-fault test (hoz/val_single_joint.py) of the joint model at this point.  The decoder
tables live in tables/<chunk> and are removed at the end.  Every step is skipped when its output exists.

    python krun.py chunk <pir> <stem> <shots> <p string> <mode: ho|pass> <seed>
"""
import os, sys, subprocess, time, shutil, gzip

HERE = os.path.dirname(os.path.abspath(__file__))
Q_OF_P = {'1e-05': 2.5e-8, '3e-05': 7.5e-8, '0.0001': 2.5e-7, '0.0003': 7.5e-7, '0.0005': 1.25e-6, '0.001': 5e-6,
          '0.002': 2e-5}


def run(argv, log):
    t0 = time.time()
    with open(log, 'w', encoding='utf-8') as L:
        r = subprocess.run([sys.executable] + argv, stdout=L, stderr=subprocess.STDOUT, cwd=os.getcwd())
    with open(log, 'a', encoding='utf-8') as L:
        L.write('exit %d, %.0fs\n' % (r.returncode, time.time() - t0))
    print('%s: exit %d in %.0fs' % (os.path.basename(log), r.returncode, time.time() - t0), flush=True)
    return r.returncode


def main():
    a = sys.argv[1:]
    assert a[0] == 'chunk', a
    pir, stem, shots, pstr, mode, seed = a[1], a[2], int(a[3]), a[4], a[5], int(a[6])
    q = Q_OF_P[pstr]
    base = os.path.dirname(os.path.dirname(os.path.abspath(stem + '.x')))     # .../R2K_set2b
    name = os.path.basename(stem)
    T = os.path.join(base, 'tables', name)
    os.makedirs(T, exist_ok=True)
    os.environ.setdefault('PROTOSIM', os.getcwd())
    jl = stem + '.jsonl'
    if not os.path.exists(jl) and os.path.exists(jl + '.gz'):
        jl = jl + '.gz'
    if not os.path.exists(stem + '.jsonl.bb6.npz'):
        run([os.path.join(HERE, 'kpass.py'), pir, jl, str(shots), repr(q), stem + '.jsonl.bb6.npz', T], stem + '.kpass.log')
    if not os.path.exists(stem + '.kvol.json'):
        run([os.path.join(HERE, 'kvol.py'), pir, jl, stem + '.engine.json', stem + '.kvol.json'], stem + '.kvol.log')
    if not os.path.exists(stem + '.kcat.npz'):
        run([os.path.join(HERE, 'k_catpass.py'), pir, jl, str(shots), repr(q), stem + '.kcat.npz', '--tables', T],
            stem + '.kcat.log')
    if mode == 'ho':
        if jl.endswith('.jsonl') and not os.path.exists(jl + '.gz'):
            with open(jl, 'rb') as fi, gzip.open(jl + '.gz', 'wb', compresslevel=1) as fo:
                shutil.copyfileobj(fi, fo)
        hoz = os.path.join(HERE, 'hoz')
        outd = os.path.join(base, 'ho'); os.makedirs(outd, exist_ok=True)
        out = os.path.join(outd, name + '.npz')
        if not os.path.exists(out):
            run([os.path.join(hoz, 'run_joint.py'), pir, stem, out, str(seed), repr(q), T], os.path.join(outd, name + '.log'))
        vd = os.path.join(base, 'val'); os.makedirs(vd, exist_ok=True)
        circ = os.path.join(base, 'hoz_circ', name)
        if not os.path.exists(os.path.join(vd, 'zslice_' + name + '.log')):
            run([os.path.join(HERE, 'zslice_tests.py'), hoz, circ, T, pir, repr(q), '5', '4'],
                os.path.join(vd, 'zslice_' + name + '.log'))
        if not os.path.exists(os.path.join(vd, 'single_' + name + '.log')):
            os.environ['B_BASE'] = os.path.join(base, 'hoz_base_' + name)
            os.makedirs(os.environ['B_BASE'], exist_ok=True)
            run([os.path.join(hoz, 'val_single_joint.py'), pir, repr(q), '--tables', T],
                os.path.join(vd, 'single_' + name + '.log'))
    shutil.rmtree(T, ignore_errors=True)
    print('done', name, flush=True)


if __name__ == '__main__':
    main()
