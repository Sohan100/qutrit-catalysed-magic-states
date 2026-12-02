"""One held-out chunk (200k attempts) of a final design, run with R12R's rcloop.sh, then checked.

    python cc_run.py DESIGN SEED

The queue worker runs this as a job step. It exits 0 only when the chunk has every output that board5.sh and the
assemble scripts need: the growth record, the rcest record, the SF-row t60s and growth records and the "rchoF done"
log line.
rcloop.sh itself exits 0 even when a stage fails, so this check is what marks a chunk done or failed.
Settings per design are those of data/ORCH/HANDOFF.md.
"""
import os, subprocess, sys

BASE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
R = BASE + '/data/R12R_rtcorr'
PROTOSIM = BASE + '/root/home/claude/work/protosim'

DESIGNS = {
    # key: circuit, tag, noise, p, q, growth flip (HANDOFF.md "Final designs")
    'sd6RA5': (R + '/pir/s8fP2IRA/s8frx_SD6_0.0005.pir', 's8frx', 'SD6', '0.0005', '2.1e-05', 'none'),
    'siR25': (R + '/pir/s10qR25/s10qrx_SI1000_0.0005.pir', 's10qrx', 'SI1000', '0.0005', '7e-06', 'x'),
    'sd6I3': (R + '/pir/s8fP2I_0.001/s8frx_SD6_0.001.pir', 's8frx', 'SD6', '0.001', '9e-05', 'none'),
    'siP3': (BASE + '/data/R11Y_yield/pir/s10qP2/s10qcrx_SI1000_0.001.pir', 's10qcrx', 'SI1000', '0.001', '1.4e-05', 'x'),
}


def dirs(key):
    """Run folder and SF-row folder of a design's held-out pool (rcrun.sh puts growth in the run folder + 'f')."""
    return R + '/out/cc/' + key, R + '/out/cc/' + key + '_hoF'


def missing(key, seed):
    pir, tag, noise, p, q, flip = DESIGNS[key]
    W, H = dirs(key)
    stem = '%s.%s.%s.s%s' % (tag, noise, p, seed)
    # mkhistF_cap.py (the SF0 rows of every board) also needs the t60s record of the flagged rows.
    need = [W + 'f/' + stem + '.r2iG.npz', W + '/' + stem + '.rcest.npz', H + '/uf/' + stem + '.r2iG.npz',
            H + '/u/' + stem + '.t60s.npz']
    out = [f for f in need if not os.path.isfile(f)]
    try:
        done = ('rchoF done %s %s' % (H, stem)) in open(R + '/out/rcrun.log').read()
    except OSError:
        done = False
    if not done:
        out.append('rcrun.log line "rchoF done %s %s"' % (H, stem))
    return out


def main():
    key, seed = sys.argv[1], sys.argv[2]
    pir, tag, noise, p, q, flip = DESIGNS[key]
    W, H = dirs(key)
    env = dict(os.environ)
    env['VIRTUAL_ENV'] = BASE + '/venv'
    env['PATH'] = BASE + '/venv/bin:' + env.get('PATH', '')
    for v in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'NUMBA_NUM_THREADS'):
        env[v] = '1'
    cmd = ['bash', R + '/code/rcloop.sh', pir, tag, noise, p, q, W, H, flip, seed]
    print('$', ' '.join(cmd), flush=True)
    rc = subprocess.call(cmd, cwd=PROTOSIM, env=env)
    gone = missing(key, seed)
    if gone:
        print('chunk incomplete (rcloop exit %d), missing:' % rc)
        for f in gone:
            print('  ' + f)
        sys.exit(1)
    print('chunk complete: %s seed %s' % (key, seed))


if __name__ == '__main__':
    main()
