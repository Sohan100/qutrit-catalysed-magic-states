"""R5C cultivation queue (after-escape points, GSJ end-to-end circuits, exact T): one worker job per chunk of about one
hour (run_cult.py --max_seconds 3300, the attempt count then follows the speed), named
jobs/queue/<1900000000+N>_CULT_<noise>_d<d1>_p<p>_s<seed>.json so it runs behind every campaign job.
Seed = 90001 + 2000 pidx + 1000 nu + 500 didx + c (pidx: 1e-3 0, 5e-4 1, 2e-3 2, 3e-4 3, 1e-4 4; nu: SI1000 0,
uniform 1; didx: d1 = 3 0, d1 = 5 1; c = chunk index 0..497, 498 is the test chunk).
Chunks per point (python3 cultq.py [--dry]): see PLAN below."""
import json, os, sys
Q = os.path.expanduser('~/mnt/qcat/jobs')
C = '{DATA}/R5C_campaign/cult'
PIDX = {'0.001': 0, '0.0005': 1, '0.002': 2, '0.0003': 3, '0.0001': 4}
# (p, noise, d1, chunks): about 10 failures at Ymax/2 where that fits (5e-4 d1=3, 2e-3), upper limits elsewhere
PLAN = [('0.0005', 'SI1000', 3, 67), ('0.0005', 'uniform', 3, 67), ('0.0005', 'SI1000', 5, 6), ('0.0005', 'uniform', 5, 6),
        ('0.002', 'SI1000', 3, 3), ('0.002', 'SI1000', 5, 19), ('0.002', 'uniform', 5, 18),
        ('0.0003', 'SI1000', 3, 6), ('0.0003', 'uniform', 3, 6), ('0.0003', 'SI1000', 5, 6), ('0.0003', 'uniform', 5, 6),
        ('0.0001', 'SI1000', 3, 6), ('0.0001', 'uniform', 3, 6), ('0.0001', 'SI1000', 5, 6), ('0.0001', 'uniform', 5, 6)]


def main(dry):
    rows = []
    blocks = {}
    for p, nz, d1, n in PLAN:
        blocks.setdefault(p, []).append((nz, d1, n))
    N = 10
    for p in ('0.0005', '0.002', '0.0003', '0.0001'):
        streams = blocks[p]
        keyed = []
        for si, (nz, d1, n) in enumerate(streams):
            for c in range(n):
                keyed.append(((c + 0.5) / n, si, c, nz, d1))
        keyed.sort()
        for _, _, c, nz, d1 in keyed:
            seed = 90001 + 2000 * PIDX[p] + 1000 * (nz == 'uniform') + 500 * (d1 == 5) + c
            rows.append((N, p, nz, d1, seed)); N += 10
    n_q = 0
    for N, p, nz, d1, seed in rows:
        nm = '%d_CULT_%s_d%d_p%s_s%d' % (1900000000 + N, nz, d1, p, seed)
        if any(os.path.exists('%s/%s/%s%s.json' % (Q, d, pre, nm)) for d in ('queue', 'done', 'failed') for pre in ('',)):
            continue
        steps = [['tool', 'mkdir', C + '/out'],
                 ['python', C + '/cult/src/run_cult.py', '--noise', nz, '--d1', str(d1), '--p', p, '--seed', str(seed),
                  '--shots', '100000000000', '--max_seconds', '3300', '--out_dir', C + '/out', '>',
                  C + '/out/%s_d%d_p%s_s%d.log' % (nz, d1, p, seed)]]
        j = {'id': nm, 'cwd': C + '/cult/src', 'steps': steps}
        if dry:
            print(json.dumps(j)); break
        json.dump(j, open('%s/queue/.%s.tmp' % (Q, nm), 'w')); os.replace('%s/queue/.%s.tmp' % (Q, nm), '%s/queue/%s.json' % (Q, nm))
        n_q += 1
    print('cultivation jobs queued', n_q, 'of', len(rows), 'N', rows[0][0], '..', rows[-1][0])


if __name__ == '__main__':
    main('--dry' in sys.argv)
