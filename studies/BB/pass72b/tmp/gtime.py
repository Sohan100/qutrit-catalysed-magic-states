import sys, time, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72b/code')
from mirror72 import JointMirror, dem_matrices
from gari72 import GariJoint
t0 = time.time()
M = JointMirror('@QCAT_ROOT@/studies/BB/pass72b/pir/p72b_SD6_0.001.pir', 9e-5)
G = GariJoint(M.dem(), M.typ)
H, L, pri, bad = dem_matrices(M.dem())
print('setup %.1fs' % (time.time() - t0), flush=True)
H = H.tocsc()
syn = np.zeros((2000, M.nd), dtype=np.uint8)
rng = np.random.default_rng(0)
cols = rng.choice(H.shape[1], 2000)
for i, c in enumerate(cols):
    syn[i, H[:, c].indices] = 1
t0 = time.time(); g = G.decode(syn); dt = time.time() - t0
print('2000 single-mechanism syndromes: %.1f ms per shot, mean its %s' % (1000 * dt / 2000, g['its'].mean(axis=0)), flush=True)
