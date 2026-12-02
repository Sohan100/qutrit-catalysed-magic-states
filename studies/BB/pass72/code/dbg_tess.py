import sys, time, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
from mirror72 import JointMirror
from tess72 import TessGap
pir, decf, q = sys.argv[1], sys.argv[2], float(sys.argv[3])
rows = [int(x) for x in sys.argv[4].split(',')]
cfgs = [tuple(int(v) for v in c.split(':')) for c in sys.argv[5].split(',')]
z = np.load(decf)
M = JointMirror(pir, q)
dem = M.dem()
syn = np.unpackbits(z['syn'], axis=1)[:, :M.nd]
print('nd', M.nd, 'errors', dem.num_errors, flush=True)
for beam, nord, pq in cfgs:
    T = TessGap(dem, beam=beam, nord=nord, pq=pq)
    tt = []
    for r in rows:
        t0 = time.time()
        W, low, cpu = T.class_weights(syn[r])
        tt.append(time.time() - t0)
        print('cfg', beam, nord, pq, 'row', r, 'nev', syn[r].sum(), 'F', round(float(z['F'][r]), 3), 'pred', z['pred'][r], 'W', np.round(W, 2), 'low', low.astype(int), 'cpu', np.round(cpu, 2), flush=True)
    print('cfg', beam, nord, pq, 'mean s per row %.2f' % np.mean(tt), flush=True)
