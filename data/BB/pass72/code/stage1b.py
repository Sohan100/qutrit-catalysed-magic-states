"""Second check of the first stage, added after the first production chunk showed a miss: an unforced Tesseract
decode (plain joint DEM, the settings of tess72.py: beam 8, two detector orders, pqlimit 5e4) of every
catalyst-accepted shot.  A shot whose Tesseract class differs from GARI's is also sent to the forced gap, because
Tesseract then holds a lighter solution in another class (forced gap <= 0).
    python stage1b.py <pir> <q> <dec.npz>
writes <stem>.stage1b.npz with tclass (c0 + 2 c1), low, cpu, disagree."""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mirror72 import JointMirror  # noqa: E402
from tess72 import TESS_SO  # noqa: E402,F401
from tesseract_decoder import tesseract, utils  # noqa: E402

pir, q, decf = sys.argv[1], float(sys.argv[2]), sys.argv[3]
z = np.load(decf)
M = JointMirror(pir, q)
cfg = tesseract.TesseractConfig(dem=M.dem(), det_beam=8, beam_climbing=True, no_revisit_dets=True, merge_errors=True,
                                pqlimit=50000, num_det_orders=2, det_order_method=utils.DetOrder.DetIndex, seed=2384753)
dec = cfg.compile_decoder()
syn = np.unpackbits(z['syn'], axis=1)[:, :M.nd]
S = len(z['F'])
tcl = np.zeros(S, dtype=np.int8)
low = np.zeros(S, dtype=bool)
cpu = np.zeros(S)
t0 = time.time()
for r in range(S):
    c0 = time.thread_time()
    e = list(dec.decode_to_errors(syn[r].astype(bool)))
    o = np.asarray(dec.get_observables_from_errors(e), dtype=int)
    tcl[r] = o[0] + 2 * o[1]
    low[r] = bool(dec.low_confidence_flag)
    cpu[r] = time.thread_time() - c0
chat = z['pred'][:, 0].astype(int) + 2 * z['pred'][:, 1].astype(int)
dis = (tcl != chat) | low
np.savez(decf[:-8] + '.stage1b.npz', tclass=tcl, low=low, cpu=cpu, disagree=dis)
print('stage1b %s: %d rows, disagree or low %d, %.3f s per row, %.0fs' % (os.path.basename(decf), S, int(dis.sum()),
                                                                          cpu.mean(), time.time() - t0))
