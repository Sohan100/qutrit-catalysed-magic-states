"""cheap stage-1 gaps against the full Tesseract gaps on calibration rows:
    python cmp_stage1.py <pir> <q> <stem> <beams>
Low-confidence classes count as +inf (no light solution found); the own class low-confidence is reported."""
import sys, time, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
from mirror72 import JointMirror
from tess72 import TessGap, DB
from stage1 import cheap_gaps
pir, q, D, beams = sys.argv[1], float(sys.argv[2]), sys.argv[3], [int(x) for x in sys.argv[4].split(',')]
z = np.load(D + '.dec.npz'); o = np.load(D + '.calgap.npz')
r = o['rows']; gfull = o['gap'] * DB
M = JointMirror(pir, q)
syn = np.unpackbits(z['syn'], axis=1)[:, :M.nd][r]
chat = o['chat']
for b in beams:
    T = TessGap(M.dem(), beam=b, nord=1, pq=20000)
    W, low, g, cpu = cheap_gaps(T, syn, chat)
    ownlow = low[np.arange(len(r)), chat]
    print('beam', b, 'rows', len(r), 'cpu/row %.3f' % cpu.mean(), 'own-class low', int(ownlow.sum()), 'other low', int(low.any(1).sum()),
          'frac cheap<30/40/50 dB: %.2f %.2f %.2f' % ((g < 30).mean(), (g < 40).mean(), (g < 50).mean()), flush=True)
    for G in (20, 30, 40):
        sel = gfull < G
        if sel.any():
            print('   full<%d: %d rows, max(cheap - full) %.1f dB, cheap values %s' % (G, sel.sum(), np.max(g[sel] - gfull[sel]), np.round(g[sel], 1)))
