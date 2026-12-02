"""misses of stage 1 for several beams at one calibration point: python cmp_beams.py <noise> <p> <seed> <G_op> <T> <beams>"""
import sys, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
from mirror72 import JointMirror
from tess72 import TessGap, DB
from stage1 import cheap_gaps
import qrule72
noise, p, seed, gop, thr = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), float(sys.argv[5])
D = '@QCAT_ROOT@/studies/BB/pass72/out/cal/p72.%s.%s.s%d' % (noise, p, seed)
z = np.load(D + '.dec.npz'); o = np.load(D + '.calgap.npz')
r = o['rows']; W = o['Wc']; chat = o['chat']
oth = np.where(np.isnan(W), np.inf, W).copy(); oth[np.arange(len(r)), chat] = np.inf; oth[np.arange(len(r)), chat ^ 3] = np.inf
g3 = (oth.min(axis=1) - W[np.arange(len(r)), chat]) * DB
M = JointMirror('@QCAT_ROOT@/studies/BB/pass72/pir/p72_%s_%s.pir' % (noise, p), qrule72.q0(noise, float(p)))
syn = np.unpackbits(z['syn'], axis=1)[:, :M.nd][r]
below = g3 < gop
for bn in sys.argv[6].split(','):
    b, nord = (int(x) for x in bn.split(':'))
    T = TessGap(M.dem(), beam=b, nord=nord, pq=20000)
    W1, low1, g1, cpu = cheap_gaps(T, syn, chat)
    flag = ~(g1 >= thr)
    print('beam', b, 'nord', nord, 'cpu/row %.2f' % cpu.mean(), 'flagged', int(flag.sum()), 'of', len(r), 'below G_op', int(below.sum()), 'misses', int((below & ~flag).sum()),
          'rows below:', [(int(r[i]), round(float(g3[i]), 1), round(float(g1[i]), 1), low1[i].astype(int).tolist()) for i in np.flatnonzero(below)], flush=True)
