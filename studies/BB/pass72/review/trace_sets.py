"""Reviewer: run named fault sets (flat locations, engine `@loc` syntax) through the engine in trace mode and print
status, lambda, nonzero detectors (ids), flipped records and F (no decoder correction).

    python trace_sets.py <engine> <pir> <nseed> name=@loc:x,z[,x,z]+@loc:... [...]
"""
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from brk import Pir, fidelity  # noqa: E402
import subprocess  # noqa: E402
import numpy as np  # noqa: E402


def trace(engine, P, faults, seed, wd):
    ff = os.path.join(wd, 'f.txt')
    open(ff, 'w').write('\n'.join(faults) + '\n')
    out = os.path.join(wd, 't.txt')
    subprocess.run([engine, P.path, 'trace', 'faults=' + ff, 'seed=%d' % seed, 'abort=0', 'out=' + out],
                   check=True, capture_output=True)
    res = dict(dets=[], nflip=0, psi=None, fx=None, fz=None, info=[])
    for L in open(out):
        s = L.split()
        if not s:
            continue
        if s[0] == 'DET' and int(s[3].split('=')[1]) != 0:
            res['dets'].append(int(s[1]))
        elif s[0] == 'REC' and int([x for x in s if x.startswith('flip=')][0].split('=')[1]) != 0:
            res['nflip'] += 1
        elif s[0] == 'STATUS':
            res['status'] = s[1]
            res['lam'] = int([x for x in s if x.startswith('lambda=')][0].split('=')[1])
        elif s[0] == 'FRAMEQ':
            res['fx'] = [int(c) for c in s[1].split('=')[1]]
            res['fz'] = [int(c) for c in s[2].split('=')[1]]
        elif s[0] == 'PSI_OUT':
            v = [float(x) for x in s[1:5]]
            res['psi'] = np.array([v[0] + 1j * v[1], v[2] + 1j * v[3]])
        elif s[0] == 'FAULT':
            res['info'].append(' '.join(s[1:]))
    return res


def main():
    engine, pir, nseed = sys.argv[1], sys.argv[2], int(sys.argv[3])
    P = Pir(pir)
    wd = tempfile.mkdtemp(prefix='trs_', dir=os.environ.get('BRK_TMP', None))
    print('PIR', pir)
    for spec in sys.argv[4:]:
        name, body = spec.split('=', 1)
        faults = []
        for f in body.split('+'):
            loc, pa = f.split(':')
            faults.append(loc + ' ' + ' '.join(pa.split(',')))
        agg = {}
        info = None
        for sd in range(2001, 2001 + nseed):
            r = trace(engine, P, faults, sd, wd)
            info = r['info']
            F = None if r['psi'] is None else round(fidelity(P, r), 4)
            key = (r['status'], r['lam'], len(r['dets']), r['nflip'], F)
            agg[key] = agg.get(key, 0) + 1
            last = r
        print(' %-28s' % name, '; '.join('%s lam=%s ndet=%d flips=%d F=%s: %d' % (k + (v,)) for k, v in agg.items()),
              '| dets of last seed', last['dets'][:20])
        for i in info:
            print('      ', i)
        sys.stdout.flush()


if __name__ == '__main__':
    main()
