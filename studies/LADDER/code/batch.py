"""Queue and run ladder chunks.

    python3 batch.py add <name> <noise> <p> <nchunks> <shots> [<tag>]   build the circuit if missing, take seeds from
                                                                       seeds.txt, append jobs to queue.txt
    python3 batch.py work <nproc>                                      run queued jobs, nproc at a time, until the
                                                                       queue is empty (jobs are claimed by rename)

Circuit names follow build_ladder.py: o<R>c<dX><dZ> (outer RxR surface code, qsurf dX x dZ catalyst), with an
optional suffix after '_' for extra knobs given in KNOB_SETS below.
Decoder prior q scales linearly with p from the final designs' values: 9e-5 at 1e-3 under SD6, 1.4e-5 under SI1000.
Run folders: studies/LADDER/out/<name>_<noise>_<p>/.
"""
import fcntl, json, os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
L = os.path.dirname(HERE)
Q0 = {'SD6': 9e-5, 'SI1000': 1.4e-5}
KNOB_SETS = {'g5': ['control="seq:5"'],      # suffix -> list of 'knob=json' strings
             'ce': ['cat_end="z"']}           # one more catalyst Z-check cycle after the last layer (N1 test)
# suffix -> seq:m partition of the catalyst (groups.py search): 5 groups of 3 on qsurf_5x3 with g_X = 2
GROUP_SETS = {'g5': [[1, 7, 12], [4, 10, 14], [0, 5, 8], [2, 9, 13], [3, 6, 11]]}
SEEDS = L + '/seeds.txt'
QUEUE = L + '/queue.txt'


def qof(noise, p):
    return '%.3g' % (Q0[noise] * float(p) / 1e-3)


def pir_path(name, noise, p):
    return '%s/pir/%s/%s_%s_%s.pir' % (L, name, name, noise, p)


def ensure_pir(name, noise, p):
    f = pir_path(name, noise, p)
    if os.path.exists(f):
        return f
    base, _, suf = name.partition('_')
    R = base[1:base.index('c')]
    cat = base[base.index('c') + 1:]
    args = [sys.executable, HERE + '/build_ladder.py', noise, str(p), '%sx%s' % (R, R), '%sx%s' % (cat[0], cat[1:]),
            '--name', name]
    for kv in KNOB_SETS.get(suf, []):
        args += ['--knob', kv]
    if suf in GROUP_SETS:
        args += ['--groups', json.dumps(GROUP_SETS[suf])]
    subprocess.check_call(args)
    return f


def take_seeds(n, why):
    with open(SEEDS, 'a+') as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        fh.seek(0)
        used = [int(l.split()[0]) for l in fh if l.strip() and not l.startswith('#')]
        s0 = max(used + [200000]) + 1
        for s in range(s0, s0 + n):
            fh.write('%d %s\n' % (s, why))
    return list(range(s0, s0 + n))


def add(name, noise, p, n, shots, tag=''):
    pir = ensure_pir(name, noise, p)
    W = '%s/out/%s_%s_%s' % (L, name, noise, p)
    seeds = take_seeds(int(n), '%s %s %s %s shots %s' % (name, noise, p, tag, shots))
    with open(QUEUE, 'a') as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        for s in seeds:
            fh.write('%s %s %s %d %s\n' % (pir, qof(noise, p), W, s, shots))
    print('queued %d chunks of %s %s %s, seeds %d-%d' % (len(seeds), name, noise, p, seeds[0], seeds[-1]))


def claim():
    with open(QUEUE, 'a+') as fh:
        fcntl.flock(fh, fcntl.LOCK_EX)
        fh.seek(0)
        lines = [l for l in fh if l.strip()]
        if not lines:
            return None
        fh.seek(0); fh.truncate()
        fh.writelines(lines[1:])
    return lines[0].split()


def work(nproc):
    procs = []
    while True:
        procs = [p for p in procs if p.poll() is None]
        if os.path.exists(L + '/STOP'):
            break
        while len(procs) < nproc:
            job = claim()
            if job is None:
                break
            procs.append(subprocess.Popen(['nice', '-n', '10', 'bash', HERE + '/lrun.sh'] + job))
        if not procs:
            break
        time.sleep(5)
    for p in procs:
        p.wait()


if __name__ == '__main__':
    if sys.argv[1] == 'add':
        add(*sys.argv[2:])
    elif sys.argv[1] == 'work':
        work(int(sys.argv[2]))
