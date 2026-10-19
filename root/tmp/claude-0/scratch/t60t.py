# t60b with the catalyst transients of post/transient.py in the Z-sector decoding (main session, 2026-10-04):
# tl2s policy, X sector LiftGap2, Z sector LiftGap2 plus per-shot transient mechanisms; gaps, soft posteriors, failures
import sys, json, math, time, numpy as np
sys.path.insert(0, '.')
from post.soft import SoftAnalyzer
from post.liftgap import LiftGap2
from post.liftgap_t import TransientExtras, decode_with_extras, rows_for
from post.decoders import fidelity
path, shots_file, n_total = sys.argv[1], sys.argv[2], int(sys.argv[3])
rejw = sys.argv[4] if len(sys.argv) > 4 else 'layers'
LAMQ = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-6
TAG = sys.argv[6] if len(sys.argv) > 6 else 'tt'
KAPPA = float(sys.argv[7]) if len(sys.argv) > 7 else 0.2
SCALE = float(sys.argv[8]) if len(sys.argv) > 8 else 1.0
t0 = time.time()
A = SoftAnalyzer(path, policy='tl2s', rejw=rejw, xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
mX, mZ = A.m['X'], A.m['Z']
lgX = mX.ilp
lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
TE = TransientExtras(path, lgZ, mZ, LAMQ, kappa=KAPPA, scale=SCALE)
print('transient table: %d patterns, total %.3g per shot' % (len(TE.T), sum(sum(v.values()) for v in TE.T.values())))
sh = A.load(shots_file); ok = sh['ok']; idx = np.flatnonzero(ok)
dec = A.decode(sh, only=ok)
Dok = sh['D'][idx]
TE.fit(Dok)
sX = mX.syndromes(Dok); sZ = mZ.syndromes(Dok)
_, pwX = lgX.soft_decode(sX)
_, pwZ0 = lgZ.soft_decode(sZ)
pZ0, gZ0 = lgZ.decode(sZ)
t1 = time.time()
exs = [TE.extras(Dok[i]) for i in range(len(idx))]
ncat = sum(1 for e in exs if e)
Xz = rows_for(lgZ, sZ)
pZ, gZ, pwZ = decode_with_extras(lgZ, Xz, exs)
print('extras for %d of %d accepted shots (%.0fs); Z decisions changed %d' % (ncat, len(idx), time.time() - t1, (pZ != pZ0).sum()))
a = dec['a'][idx]
b0 = dec['b'][idx]
bz = b0 ^ pZ0 ^ pZ
F0 = dec['F'][idx]
F = fidelity(sh['psi'][idx], a, bz) if len(idx) else np.zeros(0)
gX = dec['gX'][idx]
for name, gz, pz, FF in (('without transients', gZ0, pwZ0, F0), ('with transients', gZ, pwZ, F)):
    gmin = np.minimum(gX, gz)
    isX = np.abs(FF - 0.25) < 1e-6; isZ = FF < 1e-6
    print('--- %s: failures Xbar %d Zbar %d' % (name, isX.sum(), isZ.sum()))
    print('cut | acceptance | obs Xbar / soft X | obs Zbar / soft Z | est infid per accepted shot')
    for g in (0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120):
        acc = gmin >= g
        n = acc.sum()
        if n == 0:
            continue
        ex, ez = pwX[acc].sum(), pz[acc].sum()
        print('%3d | %.5f | %3d %9.3g | %3d %9.3g | %.3g' % (g, n / n_total, isX[acc].sum(), ex, isZ[acc].sum(), ez, (0.75 * ex + ez) / n))
cat = np.array([1 if e else 0 for e in exs], dtype=np.uint8)
np.savez(shots_file + '.' + TAG + '.npz', gX=gX, gZ=gZ, F=F, pwX=pwX, pwZ=pwZ, gZ0=gZ0, pwZ0=pwZ0, F0=F0, cat=cat)
print('total %.0fs' % (time.time() - t0))
