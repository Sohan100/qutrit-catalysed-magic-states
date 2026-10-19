"""One held-out s2qj chunk from the engine to the paired evaluation of the set-2a arms (agent R4S, round 4; round-6
step r6 added by agent R6S, see R6S_set2a/REPORT.md).

Steps, each skipped when its output exists (a re-queued job resumes; s_dec.py also resumes from its part files):
  engine   protosim <pir> direct shots=N seed=S abort=1                     -> <stem>.jsonl, <stem>.engine.json
  tables   slice tables of the point in <tables_dir> (one builder, others wait on its lock)
  bb6      production pass decode (post/bbpass.py, 'bb6 0.002 0 ok 30')    -> <stem>.bb6.npz
  post     Steane catalyst posterior on the rule-rejected shots (mu fixed from R3S's tuning, cap 1e-2) -> <stem>.post.pkl
  dec      outer decode of the recovered shots (R3S_KLIGHT=1, BB_PAIR_CAP=4e6)                         -> <stem>.dec.npz
  w30      W <= 30 supplement of the recovered shots                                                   -> <stem>.dec30.npz
  r6       round-6 catalyst posterior on the recovered shots (R6S r6score.py: wider pair search, weight-3 readout
           events, unbiased readout rates, ancilla-block channel), est_cat -> max(v4, v6)              -> <stem>.r6.npz
  vol2     stop ticks (prod rule, E2, E3), quiet preparations (A3), volumes                            -> <stem>.vol2.npz
  eval2    paired arms of this chunk                                                     -> <stem>.eval2.json, .eval2.txt
  gz       compress the jsonl (unless --keep-jsonl)
    python r4run.py <noise> <p> <seed> <shots> <out_dir> <tables_dir> <engine_exe> [--keep-jsonl] [--until STEP]
                    [--only STEP,STEP]
"""
import json
import os
import subprocess
import sys
import time
import gzip
import shutil

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r4env  # noqa: E402

Q_OF_P = {'1e-05': 2.5e-8, '3e-05': 7.5e-8, '0.0001': 2.5e-7, '0.0003': 7.5e-7, '0.0005': 1.25e-6, '0.001': 5e-6,
          '0.002': 2e-5}           # production lam_q of the set-2 pass decode (R2K krun.py)
STEPS = ('engine', 'tables', 'bb6', 'post', 'dec', 'w30', 'r6', 'vol2', 'eval2', 'gz')
R6 = os.environ.get('R6S_DIR') or os.path.normpath(os.path.join(HERE, '..', '..', 'R6S_set2a'))   # R6S code, tune, census


def env_for(step, tdir):
    e = dict(os.environ)
    for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS',
              'VECLIB_MAXIMUM_THREADS'):
        e[v] = '1'
    e['PYTHONIOENCODING'] = 'utf-8'
    e['PROTOSIM'] = r4env.PROTOSIM
    e['R3S_TABLE_DIR'] = tdir
    if step in ('dec', 'w30'):
        e['R3S_KLIGHT'] = '1'
        e['BB_PAIR_CAP'] = '4000000'
    return e


def run(argv, log, env, stdout_file=None):
    t0 = time.time()
    with open(log, 'w', encoding='utf-8') as L:
        L.write('$ ' + ' '.join(argv) + '\n')
        L.flush()
        if stdout_file:
            with open(stdout_file + '.tmp', 'w', encoding='utf-8') as O:
                r = subprocess.run(argv, stdout=O, stderr=L, env=env, cwd=r4env.PROTOSIM)
            if r.returncode == 0:
                os.replace(stdout_file + '.tmp', stdout_file)
        else:
            r = subprocess.run(argv, stdout=L, stderr=subprocess.STDOUT, env=env, cwd=r4env.PROTOSIM)
    with open(log, 'a', encoding='utf-8') as L:
        L.write('exit %d, %.0fs\n' % (r.returncode, time.time() - t0))
    return r.returncode, time.time() - t0


def ensure_tables(pir, q, tdir, log, env):
    os.makedirs(tdir, exist_ok=True)
    tag = '%s_q%g' % (os.path.basename(pir)[:-4], q)
    ready = os.path.join(tdir, tag + '.ready')
    lock = os.path.join(tdir, tag + '.lock')
    t0 = time.time()
    while not os.path.exists(ready):
        try:
            fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.close(fd)
        except FileExistsError:
            if time.time() - t0 > 1500:          # stale lock: build anyway (tables are written atomically)
                break
            time.sleep(10)
            continue
        try:
            rc, dt = run([sys.executable, os.path.join(HERE, 'r4tables.py'), pir, repr(q), tdir], log, env)
            if rc == 0:
                with open(ready, 'w') as fh:
                    fh.write('built in %.0fs\n' % dt)
            else:
                return rc
        finally:
            try:
                os.remove(lock)
            except OSError:
                pass
    if not os.path.exists(ready):
        rc, dt = run([sys.executable, os.path.join(HERE, 'r4tables.py'), pir, repr(q), tdir], log, env)
        return rc
    return 0


def st_mu(odir, noise, pstr, seed):
    return os.path.join(odir, 's2qj.%s.%s.s%d.mu.json' % (noise, pstr, seed)).replace('\\', '/')


def main():
    a = sys.argv[1:]
    noise, pstr, seed, shots, odir, tdir, exe = a[0], a[1], int(a[2]), int(a[3]), a[4], a[5], a[6]
    keep = '--keep-jsonl' in a
    until = a[a.index('--until') + 1] if '--until' in a else 'gz'
    only = a[a.index('--only') + 1].split(',') if '--only' in a else STEPS
    q = Q_OF_P.get(pstr, float(pstr) / 400)
    pir = '%s/runs/pir/s2qj_%s_%s.pir' % (r4env.PROTOSIM, noise, pstr)
    mu = os.path.join(HERE, 'tune', 'mu_%s_%s.json' % (noise, pstr))
    mu_args = ['--mu', mu] if os.path.exists(mu) else ['--fitmu', st_mu(odir, noise, pstr, seed)]   # else fit on the
    # chunk's own slot codes (no labels used)
    os.makedirs(odir, exist_ok=True)
    st = os.path.join(odir, 's2qj.%s.%s.s%d' % (noise, pstr, seed)).replace('\\', '/')
    J = st + '.jsonl'
    stat_f = st + '.r4run.json'
    stat = json.load(open(stat_f)) if os.path.exists(stat_f) else {}
    py = sys.executable
    S = os.path.join(HERE, '%s.py')
    for step in STEPS:
        if step not in only:
            continue
        env = env_for(step, tdir)
        log = '%s.%s.log' % (st, step)
        t0 = time.time()
        rc = 0
        if step == 'engine':
            if os.path.exists(st + '.engine.json') and (os.path.exists(J) or os.path.exists(J + '.gz')):
                continue
            rc, _ = run([exe, pir, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + J], log, env,
                        stdout_file=st + '.engine.json')
        elif step == 'tables':
            rc = ensure_tables(pir, q, tdir, log, env)
        elif step == 'bb6':
            if os.path.exists(st + '.bb6.npz'):
                continue
            if not os.path.exists(J) and os.path.exists(J + '.gz'):
                with gzip.open(J + '.gz', 'rb') as fi, open(J, 'wb') as fo:
                    shutil.copyfileobj(fi, fo, 1 << 22)
            rc, _ = run([py, S % 'ppass', pir, J, str(shots), repr(q), st + '.bb6.npz', tdir], log, env)
        elif step == 'post':
            if os.path.exists(st + '.post.pkl'):
                continue
            rc, _ = run([py, S % 's_post', pir, J if os.path.exists(J) else J + '.gz', repr(q), st + '.post.pkl']
                        + mu_args + ['--cap', '0.01'], log, env)
        elif step == 'dec':
            if os.path.exists(st + '.dec.npz'):
                continue
            rc, _ = run([py, S % 's_dec', pir, J if os.path.exists(J) else J + '.gz', str(shots), repr(q),
                         st + '.post.pkl', st + '.dec.npz', tdir, '--batch', '100', '--nattempt', str(shots)], log, env)
        elif step == 'w30':
            if os.path.exists(st + '.dec30.npz'):
                continue
            rc, _ = run([py, S % 's_w30', pir, J if os.path.exists(J) else J + '.gz', repr(q), st + '.post.pkl',
                         st + '.dec.npz', tdir, st + '.dec30.npz'], log, env)
        elif step == 'r6':
            if os.path.exists(st + '.r6.npz'):
                continue
            jj = J if os.path.exists(J) else J + '.gz'
            muc = os.path.join(R6, 'tune', 'muc_%s_%s.json' % (noise, pstr))
            if not os.path.exists(muc):          # readout rates fitted on the chunk's own slot codes (label free)
                muc = st + '.muc.json'
                if not os.path.exists(muc):
                    rc, _ = run([py, os.path.join(R6, 'code', 'mufit.py'), pir, muc, jj], log + '.mu', env)
                    if rc != 0:
                        sys.exit(rc)
            blk = os.path.join(R6, 'census', 'blkrates_%s_%s.json' % (noise, pstr))
            rc, _ = run([py, os.path.join(R6, 'code', 'r6score.py'), pir, jj, st + '.dec.npz', st + '.r6.npz', '--mu', muc]
                        + (['--blk', blk] if os.path.exists(blk) else []), log, env)
        elif step == 'vol2':
            if os.path.exists(st + '.vol2.npz'):
                continue
            rc, _ = run([py, S % 's_vol2', pir, J if os.path.exists(J) else J + '.gz', st + '.engine.json',
                         st + '.vol2.npz', str(shots)], log, env)
        elif step == 'eval2':
            if os.path.exists(st + '.eval2.json'):
                continue
            rc, _ = run([py, S % 's_eval2', st + '.post.pkl', st + '.bb6.npz', st + '.dec.npz', st + '.vol2.npz',
                         st + '.eval2.json', str(shots), st + '.dec30.npz'], log, env, stdout_file=st + '.eval2.txt')
        elif step == 'gz':
            if keep or not os.path.exists(J):
                continue
            with open(J, 'rb') as fi, gzip.open(J + '.gz.tmp', 'wb', compresslevel=1) as fo:
                shutil.copyfileobj(fi, fo, 1 << 22)
            os.replace(J + '.gz.tmp', J + '.gz')
            os.remove(J)
        stat[step] = dict(rc=rc, seconds=round(time.time() - t0, 1), done=time.strftime('%Y-%m-%d %H:%M:%S'))
        json.dump(stat, open(stat_f, 'w'), indent=1)
        print('%s %s: exit %d in %.0fs' % (os.path.basename(st), step, rc, time.time() - t0), flush=True)
        if rc != 0:
            sys.exit(rc)
        if step == until:
            break
    print('done', os.path.basename(st), flush=True)


if __name__ == '__main__':
    main()
