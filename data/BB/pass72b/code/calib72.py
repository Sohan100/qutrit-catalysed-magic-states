"""pass72b copy (points and seeds of pass72b, a point without its gaps is skipped).

Calibration of the first stage (stage1.py) against the full Tesseract forced gap (gap72.py, all four classes) on
the calibration rows of each point (every row GARI gets wrong plus a uniform random sample, out/cal/*.calgap.npz).

For a candidate operating cut G_op and stage-1 threshold T, a calibration row is a miss when its full gap is below
G_op but stage 1 would not flag it (cheap gap >= T with no non-converged GARI run).  Also checks that the class with
both observables flipped is never the lightest of the classes other than GARI's (so production skips it).

    python calib72.py [G_op dB] [T dB] [beam]
writes out/cal/calib_summary.json and prints a table.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mirror72 import JointMirror  # noqa: E402
from tess72 import TessGap, DB  # noqa: E402
from stage1 import cheap_gaps  # noqa: E402
import qrule72  # noqa: E402

P72 = os.path.normpath(os.path.join(HERE, '..'))
POINTS = [('SD6', '0.0005', 220031), ('SD6', '0.001', 220032), ('SI1000', '0.0005', 220033), ('SI1000', '0.001', 220034)]

g_op = float(sys.argv[1]) if len(sys.argv) > 1 else 30.0
thr = float(sys.argv[2]) if len(sys.argv) > 2 else 40.0
beam = int(sys.argv[3]) if len(sys.argv) > 3 else 2
summ = dict(G_op_dB=g_op, threshold_dB=thr, beam=beam, points=[])
for noise, p, seed in POINTS:
    D = os.path.join(P72, 'out', 'cal', 'p72b.%s.%s.s%d' % (noise, p, seed))
    pir = os.path.join(P72, 'pir', 'p72b_%s_%s.pir' % (noise, p))
    if not os.path.exists(D + '.calgap.npz'):
        print('%s %s: no calibration gaps yet, skipped' % (noise, p), flush=True)
        continue
    z = np.load(D + '.dec.npz')
    o = np.load(D + '.calgap.npz')
    r = o['rows']
    W = o['Wc']
    chat = o['chat']
    gfull = o['gap'] * DB
    bad = 1 - z['F'][r] > 1e-6
    oth = np.where(np.isnan(W), np.inf, W).copy()
    oth[np.arange(len(r)), chat] = np.inf
    dbl_min = int((np.argmin(oth, axis=1) == (chat ^ 3)).sum())
    # gap over the three classes production uses
    oth3 = oth.copy()
    oth3[np.arange(len(r)), chat ^ 3] = np.inf
    g3 = (oth3.min(axis=1) - W[np.arange(len(r)), chat]) * DB
    M = JointMirror(pir, qrule72.q0(noise, float(p)))
    T = TessGap(M.dem(), beam=beam, nord=1, pq=20000)
    syn = np.unpackbits(z['syn'], axis=1)[:, :M.nd][r]
    W1, low1, g1, cpu = cheap_gaps(T, syn, chat)
    nonconv = (z['nconv'][r] == 0).any(axis=1)
    flag = nonconv | ~(g1 >= thr)
    below = g3 < g_op
    miss = below & ~flag
    pt = dict(noise=noise, p=float(p), rows=int(len(r)), failures=int(bad.sum()),
              random_sample=int(len(r) - bad.sum()), double_flip_lightest=dbl_min,
              full_gap_below_Gop=int(below.sum()), full_gap_below_Gop_failures=int((below & bad).sum()),
              flagged=int(flag.sum()), misses=int(miss.sum()),
              max_cheap_minus_full_below_Gop=float(np.max(g1[below] - g3[below])) if below.any() else None,
              failures_full_gap_dB=[round(float(x), 1) for x in np.sort(g3[bad])],
              random_full_gap_quantiles_dB=[round(float(x), 1) for x in np.percentile(g3[~bad], [0, 1, 5, 50])],
              stage1_cpu_per_row=float(cpu.mean()), full_cpu_per_row_4classes=float(o['cpu'].sum(axis=1).mean()))
    summ['points'].append(pt)
    print(json.dumps(pt), flush=True)
json.dump(summ, open(os.path.join(P72, 'out', 'cal', 'calib_summary.json'), 'w'), indent=1)
