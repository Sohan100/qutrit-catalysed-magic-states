"""Verdicts of the single-fault test (out/single.<noise>.<p>.npz from single.py) at the cuts of results.json.
    python single_eval.py <noise> <p> [results.json]
A single fault fails if its shot passes the catalyst rules, scores at or below the cut and has 1 - F > 1e-6.
Writes single_<noise>_<p>.csv in studies/BB/soft2.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *  # noqa
from common import _pstr  # noqa

noise, p = sys.argv[1], float(sys.argv[2])
rj = sys.argv[3] if len(sys.argv) > 3 else SOFT2 + '/results.json'
z = np.load('%s/single.%s.%s.npz' % (OUT, noise, _pstr(p)))
summ = json.load(open(rj))
ctag = [t for t in summ if t.split('.')[1] == noise and abs(float('.'.join(t.split('.')[2:4])) - p) < 1e-12
        and int(t.split('.s')[-1]) < 170010]
names = sorted(k[2:] for k in z.files if k.startswith('F_') and k != 'F_raw')
nf = int(z['n_faults'])
nok = len(z['idx'])
print('%s %g: %d single faults, %d pass the catalyst rules and reach the decoder (the rest are rejected)' % (
    noise, p, nf, nok))
lines = ['score,n_faults,n_decoded,wrong_any_cut,cut,P_target,accepted,wrong_and_accepted']
for name in names:
    F = z['F_' + name]
    est = z['est_' + name]
    bad = 1 - F > FAIL
    print('  %-10s wrong corrections %d of %d (before any cut)' % (name, bad.sum(), nok))
    cuts = [('loose', np.inf)]
    if ctag and name in summ[ctag[0]]:
        cut = summ[ctag[0]][name]['cut']
        for t in ('0.001', '0.0001', '1e-05', '3e-06', '1e-06'):
            c = cut.get(t)
            if c:
                cuts.append((t, c['cut']))
    for t, cv in cuts:
        acc = np.isfinite(est) & (est <= cv)
        print('     cut %-7s (%.3g): accepted %d, wrong and accepted %d' % (t, cv, acc.sum(), (bad & acc).sum()))
        lines.append('%s,%d,%d,%d,%.6g,%s,%d,%d' % (name, nf, nok, bad.sum(), cv, t, acc.sum(), (bad & acc).sum()))
open('%s/single_%s_%s.csv' % (SOFT2, noise, _pstr(p)), 'w').write('\n'.join(lines) + '\n')
