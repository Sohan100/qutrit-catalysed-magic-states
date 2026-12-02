"""Markdown tables for REPORT.md from results.json (score.py), the timing subsets (.sub1000_7) and the ILP subsets.
    python summary.py > tables.md
"""
import glob
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *  # noqa

R = json.load(open(SOFT2 + '/results.json'))
T = ('0.001', '0.0001', '1e-05')


def cell(c, t):
    x = c['cut'].get(t)
    if not x:
        return '0'
    return '%.4f (%d)' % (x['Y'], x['k'])


def tagkey(t):
    f = t.split('.')
    return (f[1], -float('.'.join(f[2:4])), int(f[-1][1:]))


def timing(tag, name):
    f = '%s/%s.dec_%s.sub1000_7.npz' % (OUT, tag, name)
    if not os.path.exists(f):
        return float('nan')
    z = np.load(f)
    return 1e3 * (float(z['TX']) + float(z['TZ'])) / len(z['sub'])


print('## Strict rule against the soft scores, same attempts\n')
print('Yield at $P\\le10^{-3}$, $10^{-4}$, $10^{-5}$ with the failure count $k$ in brackets. "OK" is the share of '
      'attempts that pass every catalyst rule, the ceiling of any outer-code score.\n')
print('| noise | $p$ | attempts | OK | score | loose yield | $P$ loose | $P\\le10^{-3}$ | $P\\le10^{-4}$ | $P\\le10^{-5}$ |')
print('|---|---|---|---|---|---|---|---|---|---|')
KEEP = ('strict', 'prod_noW', 'prod+W30', 'mosd4', 'mosd4+W20', 'mosd4+W30', 'osd10_ms', 'osd10_ms+W20', 'clu2b',
        'mosd4|clu2b', 'mosd4@full')
for tag in sorted(R, key=tagkey):
    f = tag.split('.')
    for name in KEEP:
        c = R[tag].get(name)
        if not c:
            continue
        lo = c['cut']['loose']
        N = c['cut']['N']
        okf = max(R[tag][s]['cut']['loose']['n'] / R[tag][s]['cut']['N'] for s in R[tag]
                  if R[tag][s]['cut']['N'] == N)
        print('| %s | %s | %d | %.4f | %s | %.4f | %.1e | %s | %s | %s |' % (
            f[1], '.'.join(f[2:4]), N, okf, name, lo['Y'], lo['P'], cell(c, T[0]), cell(c, T[1]), cell(c, T[2])))
print()
print('## Decoders at $p=10^{-3}$\n')
print('| noise | decoder | logical failure rate, no cut | mean $1-F$, no cut | ms per shot | best possible yield | '
      '$P\\le10^{-3}$ | $P\\le10^{-4}$ | $P\\le10^{-5}$ |')
print('|---|---|---|---|---|---|---|---|---|')
ORDER = ('strict', 'mosd4', 'osd0_ms', 'osd7_ms', 'osd10_ms', 'osd20_ms', 'osd10_ps', 'osde7_ms', 'lsd0_ms', 'lsd10_ms',
         'clu2', 'clu2b')
for tag in sorted(R, key=tagkey):
    f = tag.split('.')
    if '.'.join(f[2:4]) != '0.001' or int(f[-1][1:]) >= 170010:
        continue
    for name in ORDER:
        c = R[tag].get(name)
        if not c:
            continue
        ms = c['ms'] if name == 'strict' else timing(tag, name)
        print('| %s | %s | %.4f | %.2e | %.1f | %.4f | %s | %s | %s |' % (
            f[1], name, c['fail_rate'], c['mean_infid'], ms, c['Y_oracle'], cell(c, T[0]), cell(c, T[1]),
            cell(c, T[2])))
print()
