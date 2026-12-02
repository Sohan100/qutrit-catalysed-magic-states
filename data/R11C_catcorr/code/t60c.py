# R11C_catcorr: the production pass decoder t60t (scratch/t60t.py) for a catalyst in correction mode.
# Differences from t60t:
#   acceptance  no two-strikes rule on the catalyst checks (the real-time decoder corrects them); the final TMX
#               string is decoded with the catalyst lookup table and the shot is kept iff the corrected lambda = 1
#               and no post-selected detector fired (catalyst preparation, copy flags; the engine aborts on those)
#   Z model     the mirror's catalyst-leak channel cat_z='auto' (Z on each CC control at half the error accumulated
#               on its target qutrit since that qutrit's last CC or correction tick); env CATZ overrides it
#               (a float rate, or 0 for t60t's model)
# Everything else is t60t: X sector LiftGap2 with the layer rejection windows and the lambda detector, Z sector
# LiftGap2 without and with the catalyst transients of post/liftgap_t.py, same npz keys, so r2i_table reads it.
#   python t60c.py <pir> <shots.jsonl[.gz]> <n_total> [rejw] [lam_q] [tag] [kappa] [scale]
import sys, os, json, gzip, time
import numpy as np
for _p in ('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim', '.'):
    if os.path.isdir(_p) and _p not in sys.path:
        sys.path.insert(0, _p)
from post.soft import SoftAnalyzer
from post.liftgap import LiftGap2
from post.liftgap_t import TransientExtras, decode_with_extras, rows_for
from post.decoders import fidelity

path, shots_file, n_total = sys.argv[1], sys.argv[2], int(sys.argv[3])
rejw = sys.argv[4] if len(sys.argv) > 4 else 'layers'
LAMQ = float(sys.argv[5]) if len(sys.argv) > 5 else 1e-6
TAG = sys.argv[6] if len(sys.argv) > 6 else 'tc'
KAPPA = float(sys.argv[7]) if len(sys.argv) > 7 else 0.2
SCALE = float(sys.argv[8]) if len(sys.argv) > 8 else 1.0
_cz = os.environ.get('CATZ', 'auto')
CATZ = _cz if _cz == 'auto' else float(_cz)
t0 = time.time()
A = SoftAnalyzer(path, policy='tl2s', rejw=rejw, xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark', cat_z=CATZ)
mX, mZ = A.m['X'], A.m['Z']
lgX = mX.ilp
lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
TE = TransientExtras(path, lgZ, mZ, LAMQ, kappa=KAPPA, scale=SCALE)
print('cat_z %s, Z-sector leak channel mean %.3g; transient table: %d patterns' % (
    CATZ, A.notes['Z'].get('cat_z_mean', 0.0), len(TE.T)))
sh = A.load(shots_file)
# the rows A.load kept (same filter), for their final strings
op = gzip.open if shots_file.endswith('.gz') else open
fin = []
with op(shots_file, 'rt') as fh:
    for l in fh:
        d = json.loads(l)
        if d.get('st') in ('accepted', 'completed') and 'fin' in d:
            fin.append(d['fin'])
assert len(fin) == sh['D'].shape[0]
D = sh['D']
ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
lam_c, _ = A.catfinal.decode(fin, correct=True)
ok = (lam_c == 1) & ~D[:, ps].any(axis=1)
sh['ok'] = ok
idx = np.flatnonzero(ok)
print('rows %d (of %d attempts), corrected lambda = 1: %d' % (len(ok), n_total, len(idx)))
dec = A.decode(sh, only=ok)
Dok = D[idx]
TE.fit(Dok)
sX = mX.syndromes(Dok); sZ = mZ.syndromes(Dok)
_, pwX = lgX.soft_decode(sX)
_, pwZ0 = lgZ.soft_decode(sZ)
pZ0, gZ0 = lgZ.decode(sZ)
t1 = time.time()
exs = [TE.extras(Dok[i]) for i in range(len(idx))]
Xz = rows_for(lgZ, sZ)
pZ, gZ, pwZ = decode_with_extras(lgZ, Xz, exs)
print('extras for %d of %d kept shots (%.0fs); Z decisions changed %d' % (
    sum(1 for e in exs if e), len(idx), time.time() - t1, int((pZ != pZ0).sum())))
a = dec['a'][idx]
bf = (sh['fz'][idx][:, A.xbar_pos].sum(axis=1) % 2).astype(np.uint8)     # frame part of the Z-sector exponent
F0 = fidelity(sh['psi'][idx], a, bf ^ pZ0) if len(idx) else np.zeros(0)
F = fidelity(sh['psi'][idx], a, bf ^ pZ) if len(idx) else np.zeros(0)
gX = dec['gX'][idx]
for name, gz, pz, FF in (('without transients', gZ0, pwZ0, F0), ('with transients', gZ, pwZ, F)):
    gmin = np.minimum(gX, gz)
    isX = np.abs(FF - 0.25) < 1e-6; isZ = FF < 1e-6
    print('--- %s: failures Xbar %d Zbar %d, other 1-F > 1e-6: %d' % (
        name, isX.sum(), isZ.sum(), int(((1 - FF) > 1e-6).sum() - isX.sum() - isZ.sum())))
    print('cut | acceptance | obs Xbar / soft X | obs Zbar / soft Z | other 1-F > 1e-6 | est infid per accepted shot')
    for g in (0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120):
        acc = gmin >= g
        n = acc.sum()
        if n == 0:
            continue
        ex, ez = pwX[acc].sum(), pz[acc].sum()
        oth = int((((1 - FF) > 1e-6) & ~isX & ~isZ & acc).sum())
        print('%3d | %.5f | %3d %9.3g | %3d %9.3g | %3d | %.3g' % (g, n / n_total, isX[acc].sum(), ex, isZ[acc].sum(),
                                                                ez, oth, (0.75 * ex + ez) / n))
cat = np.array([1 if e else 0 for e in exs], dtype=np.uint8)
np.savez(shots_file + '.' + TAG + '.npz', gX=gX, gZ=gZ, F=F, pwX=pwX, pwZ=pwZ, gZ0=gZ0, pwZ0=pwZ0, F0=F0, cat=cat,
         idx_ok=idx.astype(np.int64))
print('total %.0fs' % (time.time() - t0))
