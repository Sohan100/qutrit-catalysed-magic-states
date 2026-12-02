"""One fault-order (strat) chunk of a sweep circuit at one p: every attempt has exactly K faults in the pass (engine
strat mode, locations drawn by rate odds), then the same pipeline as swrun.py at q0(p): pass acceptance, pass, growth
into 11x11 with growth noise sampled directly at p, rcest and the SF rows.
    python stratrun.py <family sd6P|siP> <p> <K> <seed> <shots>
Run folders: studies/R12R_rtcorr/out/sw/strat/k<K>/<family>_<p>/q<q0>  (+ 'f' for growth, + '_hoF' for the SF rows).
Boards: swboard.sh strat/k<K> <family> <p> <q0> writes sweep/hist/strat/k<K>/. Exits 0 only when every output the
boards need exists (swrun.missing).
"""
import os, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
SW = os.path.dirname(HERE)
sys.path.insert(0, SW)
import swplan as S  # noqa: E402
from swrun import BASE, PROTOSIM, FAM, pir_of, dirs, missing  # noqa: E402


def main():
    fam, p, k, seed, shots = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5]
    noise, stem, flip = FAM[fam]
    pir = pir_of(fam, p)
    if not os.path.isfile(pir):
        sys.exit('no circuit ' + pir)
    q = S.qstr(S.q0(fam, p))
    mode = 'strat/k%d' % k
    W, H = dirs(mode, fam, p, q)
    os.makedirs(W, exist_ok=True)
    env = dict(os.environ)
    env['VIRTUAL_ENV'] = BASE + '/venv'
    env['PATH'] = BASE + '/venv/bin:' + env.get('PATH', '')
    env['STRAT_K'] = str(k)
    env['STRAT_SHOTS'] = shots
    for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
        env[v] = '1'
    cmd = ['bash', HERE + '/stratloop.sh', pir, stem, noise, p, q, W, H, flip, seed]
    print('$', ' '.join(cmd), flush=True)
    rc = subprocess.call(cmd, cwd=PROTOSIM, env=env)
    gone = missing(mode, fam, p, q, seed)
    if gone:
        print('incomplete (stratloop exit %d), missing:' % rc)
        for f in gone:
            print('  ' + f)
        sys.exit(1)
    print('chunk complete: strat k=%d %s %s seed %s, %s shots, q %s' % (k, fam, p, seed, shots, q))


if __name__ == '__main__':
    main()
