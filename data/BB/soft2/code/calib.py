"""What predicts a failure among OK shots: failure rate in bins of the gap and of the lighter-class weight, and the
yield-at-P of light-shot rules (reject W_lo > Wmax in either sector) combined with the gap score.
    python calib.py <tag> <decoder>
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *  # noqa

tag, name = sys.argv[1], sys.argv[2]
b = np.load('%s/%s.base.npz' % (OUT, tag))
z = np.load('%s/%s.dec_%s.npz' % (OUT, tag, name))
N = int(b['n_total'])
inf = 1 - z['F']
bad = inf > FAIL
wlo = np.maximum(z['wX'].min(axis=1), z['wZ'].min(axis=1))
wsum = z['wX'].min(axis=1) + z['wZ'].min(axis=1)
g = np.minimum(z['gX'], z['gZ'])
est = est_from_gaps(z['gX'], z['gZ'])
print('%s %s: OK %d, failures %d' % (tag, name, len(inf), bad.sum()))
print('failure rate by max(W_lo X, W_lo Z) in nats')
for lo, hi in ((0, 5), (5, 10), (10, 15), (15, 20), (20, 25), (25, 30), (30, 40), (40, 60), (60, 1e9)):
    m = (wlo >= lo) & (wlo < hi)
    print('  [%g, %g): %6d shots, %5d fail, rate %.4f' % (lo, hi, m.sum(), bad[m].sum(), bad[m].mean() if m.sum() else 0))
print('failure rate by min(gX, gZ) in dB, among W_lo <= 20')
for lo, hi in ((0, 10), (10, 20), (20, 30), (30, 40), (40, 50), (50, 60), (60, 80), (80, 100), (100, 1e9)):
    m = (g >= lo) & (g < hi) & (wlo <= 20)
    print('  [%g, %g): %6d shots, %5d fail, rate %.4f' % (lo, hi, m.sum(), bad[m].sum(), bad[m].mean() if m.sum() else 0))
print('light-shot rule + gap score: Wmax | loose Y, k | Y at P<=1e-3, 1e-4, 1e-5')
for wmax in (10, 15, 20, 25, 30, 40, 1e9):
    sc = np.where(wlo <= wmax, est, np.inf)
    ct = cut_table(sc, inf, N, (1e-3, 1e-4, 1e-5))
    cells = ['%.4f k%d' % (ct[t]['Y'], ct[t]['k']) if ct[t] else 'none' for t in (1e-3, 1e-4, 1e-5)]
    print('  %5g | %.4f k%d | %s' % (wmax, ct['loose']['Y'], ct['loose']['k'], ' | '.join(cells)))
print('weight-only score (sum of W_lo): loose and P cuts')
ct = cut_table(wsum, inf, N, (1e-3, 1e-4, 1e-5))
print('  ', fmt_cut(ct['loose']), '|', ' | '.join(fmt_cut(ct[t]) for t in (1e-3, 1e-4, 1e-5)))
