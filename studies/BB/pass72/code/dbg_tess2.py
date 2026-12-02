"""timing and accuracy of Tesseract configurations on the classes next to GARI's (single flips) and GARI's own"""
import sys, time, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
from mirror72 import JointMirror
from tess72 import forced_dem
from tesseract_decoder import tesseract, utils
pir, decf, q = sys.argv[1], sys.argv[2], float(sys.argv[3])
rows = [int(x) for x in sys.argv[4].split(',')]
cfgs = [tuple(int(v) for v in c.split(':')) for c in sys.argv[5].split(',')]
z = np.load(decf)
M = JointMirror(pir, q)
fd = forced_dem(M.dem())
syn = np.unpackbits(z['syn'], axis=1)[:, :M.nd]
for beam, nord, pq in cfgs:
    cfg = tesseract.TesseractConfig(dem=fd, det_beam=beam, beam_climbing=True, no_revisit_dets=True, merge_errors=True,
                                    pqlimit=pq, num_det_orders=nord, det_order_method=utils.DetOrder.DetIndex, seed=2384753)
    dec = cfg.compile_decoder()
    tt = 0
    for r in rows:
        ch = int(z['pred'][r][0]) + 2 * int(z['pred'][r][1])
        out = []
        for c in (ch, ch ^ 1, ch ^ 2):
            full = np.concatenate([syn[r], [bool(c & 1), bool(c & 2)]]).astype(bool)
            t0 = time.thread_time()
            e = list(dec.decode_to_errors(full))
            low = dec.low_confidence_flag
            w = np.inf if low else dec.cost_from_errors(e)
            dt = time.thread_time() - t0
            tt += dt
            out.append('%d:%.2f(%.1fs)' % (c, w, dt))
        print('cfg', beam, nord, pq, 'row', r, ' '.join(out), flush=True)
    print('cfg', beam, nord, pq, 'mean s per row %.1f' % (tt / len(rows)), flush=True)
