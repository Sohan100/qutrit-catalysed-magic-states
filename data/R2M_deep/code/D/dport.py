"""XZ_hyb of D_outer ported to the deep set-3b designs (agent R2M_deep).  Paired with production on one chunk:
for the production-accepted shots whose production estimate est_p = 0.75 pwX + pwZ (t60t npz) is at least THETA, the
X and Z decisions conditioned on the Y partners of the other sector's solution (corrdec.cond_weights, jdem.JointDEM),
and the score shifted by the change of the conditional gap (D's 'XZ_hyb', an_corr3.py).  Shots below THETA keep the
production decision and score (the rule is part of the decoder definition).
F is exact: the production values a, b are recomputed as t60t.py does (A.decode, then b ^= pZ0 ^ pZ with the
transient extras) and checked against the t60t npz; a candidate decision change flips a or b.
    python dport.py <pir> <shots.jsonl[.gz]> <n_total> <q> <t60t npz> <out.npz> [THETA=1e-6] [limit]
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "NUMBA_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import sys, json, gzip, time, math, tempfile, shutil
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
PROTO = os.environ.get('PROTOSIM') or next(p for p in ('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim') if os.path.isdir(p))
os.environ['PROTOSIM'] = PROTO
sys.path.insert(0, PROTO)
os.chdir(PROTO)
from post.soft import SoftAnalyzer  # noqa: E402
from post.liftgap import LiftGap2  # noqa: E402
from post.liftgap_t import TransientExtras, decode_with_extras, rows_for  # noqa: E402
from post.liftgap_t import soft_weights as soft_weights_t  # noqa: E402
from post.decoders import fidelity  # noqa: E402
from corrdec import SectorGraph, cond_weights  # noqa: E402
from jdem import JointDEM  # noqa: E402

pir, shots, n_total, LAMQ, prod_npz, out = (os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), int(sys.argv[3]),
                                            float(sys.argv[4]), os.path.abspath(sys.argv[5]), os.path.abspath(sys.argv[6]))
THETA = float(sys.argv[7]) if len(sys.argv) > 7 else 1e-6
LIMIT = int(sys.argv[8]) if len(sys.argv) > 8 else 0
t0 = time.time()
A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
mX, mZ = A.m['X'], A.m['Z']
lgX = mX.ilp
lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
TE = TransientExtras(pir, lgZ, mZ, LAMQ, kappa=0.2, scale=1.0)
if shots.endswith('.gz'):
    tmpd = tempfile.mkdtemp()
    raw = os.path.join(tmpd, 'shots.jsonl')
    with gzip.open(shots, 'rb') as fi, open(raw, 'wb') as fo:
        shutil.copyfileobj(fi, fo)
else:
    tmpd, raw = None, shots
sh = A.load(raw)
if tmpd:
    shutil.rmtree(tmpd)
ok = sh['ok']
idx = np.flatnonzero(ok)
n = len(idx)
zp = np.load(prod_npz)
assert len(zp['F']) == n, (len(zp['F']), n)
est_p = 0.75 * zp['pwX'] + zp['pwZ']
TE.fit(sh['D'][idx])
sel = np.flatnonzero(est_p >= THETA)
if LIMIT:
    sel = sel[:LIMIT]
ns = len(sel)
rows = idx[sel]
mask = np.zeros(len(ok), dtype=bool)
mask[rows] = True
dec = A.decode(sh, only=mask)
Dok = sh['D'][rows]
sX = mX.syndromes(Dok); sZ = mZ.syndromes(Dok)
_, pwX = lgX.soft_decode(sX)                      # as t60t (flags not zeroed: LiftGap2 drops them)
pZ0, gZ0 = lgZ.decode(sZ)
exs = [TE.extras(Dok[i]) for i in range(ns)]
Xz = rows_for(lgZ, sZ)
pZ, gZ, pwZ = decode_with_extras(lgZ, Xz, exs)
a = dec['a'][rows].astype(np.uint8)
b = (dec['b'][rows] ^ pZ0 ^ pZ).astype(np.uint8)
psi = sh['psi'][rows]
F = fidelity(psi, a, b) if ns else np.zeros(0)
nmis = int(np.sum(np.abs(F - zp['F'][sel]) > 1e-9)) if ns else 0
print('rows %d, accepted %d, subset est>=%.1e: %d (%.0fs); production F reproduced except %d, pw max rel diff X %.1e Z %.1e'
      % (sh['rows'], n, THETA, ns, time.time() - t0, nmis,
         np.max(np.abs(pwX - zp['pwX'][sel]) / np.maximum(zp['pwX'][sel], 1e-300)) if ns else 0,
         np.max(np.abs(pwZ - zp['pwZ'][sel]) / np.maximum(zp['pwZ'][sel], 1e-300)) if ns else 0), flush=True)
# D's quantities (run_corr.py), on the flag-zeroed syndromes as A.decode
sXz = sX.copy(); sZz = sZ.copy()
if mX.flag_cols:
    sXz[:, mX.flag_cols] = 0
if mZ.flag_cols:
    sZz[:, mZ.flag_cols] = 0
Xx = rows_for(lgX, sXz)
Xz2 = rows_for(lgZ, sZz)
predX, gX = lgX.decode(sXz)
assert np.array_equal(predX.astype(np.uint8), (dec['a'][rows] ^ (sh['fx'][rows][:, A.zbar_pos].sum(axis=1) % 2)).astype(np.uint8))
predZ, gZd, _ = decode_with_extras(lgZ, Xz2, exs)
WX = np.zeros((ns, 2)); WZ = np.zeros((ns, 2))
cx, cz = {}, {}
for i in range(ns):
    k = Xx[i].tobytes()
    r = cx.get(k)
    if r is None:
        r = lgX.soft_weights(Xx[i]); cx[k] = r
    WX[i] = r
    k = (Xz2[i].tobytes(), tuple((d.tobytes(), t, round(w, 6)) for d, t, w, x in exs[i]))
    r = cz.get(k)
    if r is None:
        r = soft_weights_t(lgZ, Xz2[i], exs[i]); cz[k] = r
    WZ[i] = r
sgX = SectorGraph(lgX)
sgZ = SectorGraph(lgZ)
J = JointDEM(pir, mX, mZ, lgX, lgZ, LAMQ)
print('joint DEM', J.notes, '(%.0fs)' % (time.time() - t0), flush=True)
res = {k: np.full(ns, np.nan) for k in ('w0Zc', 'w1Zc', 'W0Zc', 'W1Zc', 'w0Xc', 'w1Xc', 'W0Xc', 'W1Xc')}
recfail = 0
cacheZ, cacheX = {}, {}
t1 = time.time()
for i in range(ns):
    w0, w1 = lgX.weights(Xx[i])
    cX = 0 if w0 <= w1 else 1
    wv, keys = sgX.recover(Xx[i], cX)
    if keys is None:
        recfail += 1
        keys = []
    part = J.partners(keys, 'XZ')
    key = (Xz2[i].tobytes(), tuple(sorted((k[0], k[1], round(p, 9)) for k, p in part.items())),
           tuple((d.tobytes(), t, round(w, 6)) for d, t, w, x in exs[i]))
    r = cacheZ.get(key)
    if r is None:
        r = cond_weights(sgZ, Xz2[i], {(k[0], k[1], k[2]): p for k, p in part.items()}, exs[i])
        cacheZ[key] = r
    res['w0Zc'][i], res['w1Zc'][i], res['W0Zc'][i], res['W1Zc'][i] = r
    cZ = int(predZ[i])
    wv, keysZ = sgZ.recover(Xz2[i], cZ, exs[i])
    if keysZ is None:
        recfail += 1
        keysZ = []
    partX = J.partners(keysZ, 'ZX')
    keyx = (Xx[i].tobytes(), tuple(sorted((k[0], k[1], k[2], round(p, 9)) for k, p in partX.items())))
    r2 = cacheX.get(keyx)
    if r2 is None:
        r2 = cond_weights(sgX, Xx[i], {(k[0], k[1], k[2]): p for k, p in partX.items() if not k[3]})
        cacheX[keyx] = r2
    res['w0Xc'][i], res['w1Xc'][i], res['W0Xc'][i], res['W1Xc'][i] = r2
    if i % 500 == 0:
        print('  %d/%d (%.0fs)' % (i, ns, time.time() - t1), flush=True)
LN = np.log(10) / 10


def sig(L):
    return 1 / (1 + np.exp(-np.clip(L, -700, 700)))


def lo(W0, W1, pred):
    a_ = np.where(pred == 1, W0, W1); b_ = np.where(pred == 1, W1, W0)
    return np.log(np.maximum(a_, 1e-300)) - np.log(np.maximum(b_, 1e-300))


hy = {}
for s, pp, W, w0c, w1c, g_db in (('X', predX, WX, res['w0Xc'], res['w1Xc'], gX), ('Z', predZ, WZ, res['w0Zc'], res['w1Zc'], gZd)):
    pc = (w1c < w0c).astype(np.uint8)
    gc = np.abs(w1c - w0c)
    gp = g_db * LN * np.where(pc == pp, 1, -1)
    Lm = lo(W[:, 0], W[:, 1], pc)
    hy[s] = (pc, sig(Lm - (gc - gp)))
pcX, hX = hy['X']; pcZ, hZ = hy['Z']
aD = (a ^ predX.astype(np.uint8) ^ pcX).astype(np.uint8)
bD = (b ^ pZ.astype(np.uint8) ^ pcZ).astype(np.uint8)
FD = fidelity(psi, aD, bD) if ns else np.zeros(0)
estD = 0.75 * hX + hZ
print('XZ_hyb done (%.0fs), recovery failures %d; decisions changed X %d Z %d; failures prod %d -> XZ_hyb %d (subset)'
      % (time.time() - t1, recfail, int((pcX != predX).sum()), int((pcZ != pZ).sum()),
         int((1 - F > 1e-6).sum()), int((1 - FD > 1e-6).sum())), flush=True)
np.savez(out, sel=sel, n_acc=n, n_total=n_total, theta=THETA, F=F, est_p=est_p[sel], estD=estD, FD=FD,
         pcX=pcX, pcZ=pcZ, predX=predX, predZ=pZ, hX=hX, hZ=hZ, nmis=nmis, recfail=recfail, **res)
print('total %.0fs' % (time.time() - t0))
