"""One chunk (200k attempts) of a sweep circuit at one p, decoded at one or more values of the decoder prior q.
    python swrun.py <mode train|ho> <family sd6RA|sd6P|siR2|siP> <p> <seed> <q>[,<q>...]
The engine runs once, in the folder of the first q. The folder of every other q links to the engine outputs and runs
the rest of R12R's rcloop.sh (pass acceptance, pass, growth, rcest, SF rows) with its own q, so the q values see the
same noise samples. The queue worker runs this as a job step. It exits 0 only when every q has the outputs the boards
need (as data/ORCH/cc/cc_run.py checks).
Circuits: data/ORCH/cc/sweep/pir/<family>_<p>/ (build_sweep.py). Run folders:
    data/R12R_rtcorr/out/sw/<mode>/<family>_<p>/q<q>   (+ 'f' for growth, + '_hoF' for the SF rows)
"""
import os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..'))
R = BASE + '/data/R12R_rtcorr'
PROTOSIM = BASE + '/root/home/claude/work/protosim'
FAM = {  # family: noise, circuit stem, growth flip (HANDOFF.md final designs)
    'sd6RA': ('SD6', 's8frx', 'none'), 'sd6P': ('SD6', 's8frx', 'none'),
    'siR2': ('SI1000', 's10qrx', 'x'), 'siP': ('SI1000', 's10qrx', 'x')}
ENGINE = ('.engine.json', '.all.engine.json', '.jsonl', '.flag.jsonl', '.split.log')


def pir_of(fam, p):
    noise, stem, flip = FAM[fam]
    return '%s/pir/%s_%s/%s_%s_%s.pir' % (HERE, fam, p, stem, noise, p)


def dirs(mode, fam, p, q):
    W = '%s/out/sw/%s/%s_%s/q%s' % (R, mode, fam, p, q)
    return W, W + '_hoF'


def missing(mode, fam, p, q, seed):
    noise, stem, flip = FAM[fam]
    W, H = dirs(mode, fam, p, q)
    s = '%s.%s.%s.s%s' % (stem, noise, p, seed)
    need = [W + 'f/' + s + '.r2iG.npz', W + '/' + s + '.rcest.npz', H + '/uf/' + s + '.r2iG.npz', H + '/u/' + s + '.t60s.npz']
    out = [f for f in need if not os.path.isfile(f)]
    try:
        done = ('rchoF done %s %s' % (H, s)) in open(R + '/out/rcrun.log').read()
    except OSError:
        done = False
    if not done:
        out.append('rcrun.log line "rchoF done %s %s"' % (H, s))
    return out


def main():
    mode, fam, p, seed, qs = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], sys.argv[5].split(',')
    noise, stem, flip = FAM[fam]
    pir = pir_of(fam, p)
    if not os.path.isfile(pir):
        sys.exit('no circuit ' + pir)
    env = dict(os.environ)
    env['VIRTUAL_ENV'] = BASE + '/venv'
    env['PATH'] = BASE + '/venv/bin:' + env.get('PATH', '')
    for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
        env[v] = '1'
    s = '%s.%s.%s.s%s' % (stem, noise, p, seed)
    W0 = dirs(mode, fam, p, qs[0])[0]
    bad = []
    for i, q in enumerate(qs):
        W, H = dirs(mode, fam, p, q)
        os.makedirs(W, exist_ok=True)
        if i:   # share the engine run of the first q
            for e in ENGINE:
                src, dst = W0 + '/' + s + e, W + '/' + s + e
                if os.path.exists(src) and not os.path.lexists(dst):
                    os.symlink(src, dst)
        cmd = ['bash', R + '/code/rcloop.sh', pir, stem, noise, p, q, W, H, flip, seed]
        print('$', ' '.join(cmd), flush=True)
        rc = subprocess.call(cmd, cwd=PROTOSIM, env=env)
        gone = missing(mode, fam, p, q, seed)
        if gone:
            print('q %s incomplete (rcloop exit %d), missing:' % (q, rc))
            for f in gone:
                print('  ' + f)
            bad.append(q)
        else:
            print('q %s complete' % q, flush=True)
    if bad:
        sys.exit(1)
    print('chunk complete: %s %s %s seed %s, q %s' % (mode, fam, p, seed, ','.join(qs)))


if __name__ == '__main__':
    main()
