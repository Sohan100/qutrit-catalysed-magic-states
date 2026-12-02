import sys, math, numpy as np, pymatching
from gapmem import build, dem_with_L, calib
d, rounds, p, shots = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
c = build(d, rounds, p); demL, nd, bad = dem_with_L(c)
m = pymatching.Matching.from_detector_error_model(demL)
det, obs = c.compile_detector_sampler().sample(shots, separate_observables=True)
S = np.zeros((shots, nd + 1), dtype=np.uint8); S[:, :nd] = det
_, w0 = m.decode_batch(S, return_weights=True); S[:, nd] = 1; _, w1 = m.decode_batch(S, return_weights=True)
err = ((w1 < w0).astype(np.uint8) ^ obs[:, 0].astype(np.uint8))
gdb = np.abs(w1 - w0) * 10 / math.log(10)
print('d %d rounds %d p %g shots %d P_L %.3g' % (d, rounds, p, shots, err.mean()))
for lo, hi, n, ne, o, pr in calib(gdb, err):
    print('  gap [%2d,%2d) n %7d err %5d obs %.3g pred %.3g' % (lo, hi, n, ne, o, pr))
for cut in (40, 60, 80, 100, 120, 140):
    acc = gdb >= cut
    pred = np.sum(1 / (1 + 10 ** (gdb[acc] / 10))) / max(acc.sum(), 1)
    print('  cut %3d acc %.4f predicted P_L|acc %.3g' % (cut, acc.mean(), pred))
