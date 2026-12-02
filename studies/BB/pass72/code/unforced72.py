"""Unforced Tesseract decode (plain joint DEM, beam B, detector orders K) of selected rows: its class against GARI's.
A disagreement means the lightest solution Tesseract finds lies in another class, so the forced gap is <= 0.
    python unforced72.py <pir> <q> <dec.npz> <rows.npy|comma list> [beam] [orders]"""
import sys, time, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
from mirror72 import JointMirror
from tess72 import TESS_SO  # noqa: F401  (sets the module path)
from tesseract_decoder import tesseract, utils
pir, q, decf, rs = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4]
beam = int(sys.argv[5]) if len(sys.argv) > 5 else 8
nord = int(sys.argv[6]) if len(sys.argv) > 6 else 2
z = np.load(decf)
rows = np.load(rs) if rs.endswith('.npy') else np.array([int(x) for x in rs.split(',')])
M = JointMirror(pir, q)
cfg = tesseract.TesseractConfig(dem=M.dem(), det_beam=beam, beam_climbing=True, no_revisit_dets=True, merge_errors=True,
                                pqlimit=50000, num_det_orders=nord, det_order_method=utils.DetOrder.DetIndex, seed=2384753)
dec = cfg.compile_decoder()
syn = np.unpackbits(z['syn'], axis=1)[:, :M.nd]
for r in rows:
    t0 = time.thread_time()
    e = list(dec.decode_to_errors(syn[r].astype(bool)))
    obs = np.asarray(dec.get_observables_from_errors(e), dtype=int)
    print('row', r, 'F', round(float(z['F'][r]), 3), 'GARI', z['pred'][r], 'Tesseract', obs, 'low', dec.low_confidence_flag,
          'cpu %.2f' % (time.thread_time() - t0), flush=True)
