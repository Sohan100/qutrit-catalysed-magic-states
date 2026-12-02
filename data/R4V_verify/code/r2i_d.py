"""D's XZ_hyb correlated decoding (D_outer/code: corrdec.py, jdem.py, the XZ_hyb score of an_corr3.py), applied
to the production-accepted shots of a chunk whose production score est = 0.75 pwX + pwZ (t60t npz) is >= thr.
D's decisions are applied relative to the production correction (the output is flipped in a sector exactly when D's
conditional decision differs from the production LiftGap2 decision), so F is exact.  Identical (X row, Z row,
extras) keys are decoded once.

    python3 r2i_d.py <tag[::outprefix]> <pir> <q> <thr>      -> <outprefix>.r2iD.npz
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import glob
import json
import sys
import time

import numpy as np


def _first(*ps):
    for p in ps:
        if p and os.path.isdir(p):
            return p
    return None


HERE = os.path.dirname(os.path.abspath(__file__))
PROTO = _first('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim')
DCODE = _first('@QCAT_ROOT@/data/D_outer/code', os.path.join(HERE, '..', 'dcode'))
CCODE = _first('@QCAT_ROOT@/data/C_catrule/code', '@QCAT_ROOT@/data/C_catrule/code')
os.environ['PROTOSIM'] = PROTO
for _p in (PROTO, CCODE, DCODE):
    if _p not in sys.path:
        sys.path.insert(0, _p)
LN = np.log(10) / 10


def lo(W0, W1, pred):
    a = np.where(pred == 1, W0, W1)
    b = np.where(pred == 1, W1, W0)
    return np.log(np.maximum(a, 1e-300)) - np.log(np.maximum(b, 1e-300))


def sig(L):
    return 1 / (1 + np.exp(-np.clip(L, -700, 700)))


def main():
    tagspec, pir, q, thr = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
    tag, outp = (tagspec.split('::') + [None])[:2]
    outp = outp or tag
    if os.path.exists(outp + '.r2iD.npz'):
        return
    t0 = time.time()
    from post.soft import SoftAnalyzer
    from post.liftgap import LiftGap2
    from post.liftgap_t import TransientExtras, decode_with_extras, rows_for
    from post.liftgap_t import soft_weights as soft_weights_t
    from post.decoders import fidelity
    from shots import load_rows
    from corrdec import SectorGraph, cond_weights
    from jdem import JointDEM
    A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=q, rej_mode='mark')
    mX, mZ = A.m['X'], A.m['Z']
    lgX = mX.ilp
    lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
    TE = TransientExtras(pir, lgZ, mZ, q, kappa=0.2, scale=1.0)
    sf = tag + '.jsonl' if os.path.exists(tag + '.jsonl') else tag + '.jsonl.gz'
    r = load_rows(sf, A.ndet, len(A.outer['data_ids']))
    D = r['D']
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    psok = ~D[:, ps].any(axis=1)
    lam_raw, syn0 = A.catfinal.decode(r['fin'], correct=False)
    ok = psok & A.cser.accept_matrix2(D) & syn0 & (lam_raw == 1)
    idx = np.flatnonzero(ok)
    TE.fit(D[idx])
    z = np.load(sorted(glob.glob(tag + '.jsonl.q*.npz'))[0])
    assert len(z['F']) == len(idx)
    est_p = 0.75 * z['pwX'] + z['pwZ']
    sel = np.flatnonzero(est_p >= thr)
    rows = idx[sel]
    S = len(rows)
    print('accepted %d, selected %d (est >= %.1e)' % (len(idx), S, thr), flush=True)
    mask = np.zeros(D.shape[0], dtype=bool)
    mask[rows] = True
    sh = dict(D=D, fx=r['fx'], fz=r['fz'], psi=r['psi'], ok=mask)
    dec = A.decode(sh, only=mask)
    Dk = D[rows]
    sZ = mZ.syndromes(Dk)
    pZ0, gZ0 = lgZ.decode(sZ)
    exs = [TE.extras(D[i]) for i in rows]
    pZt, gZ, pwZ = decode_with_extras(lgZ, rows_for(lgZ, sZ), exs)
    a_prod = dec['a'][rows].astype(np.uint8)
    b_prod = (dec['b'][rows] ^ pZ0 ^ pZt).astype(np.uint8)
    psi = r['psi'][rows]
    F_prod = fidelity(psi, a_prod, b_prod)
    nmis = int(np.sum(np.abs(F_prod - z['F'][sel]) > 1e-9))
    # D's inputs (run_corr.py)
    sX = mX.syndromes(Dk)
    sZf = sZ.copy()
    if mX.flag_cols:
        sX[:, mX.flag_cols] = 0
    if mZ.flag_cols:
        sZf[:, mZ.flag_cols] = 0
    Xx = rows_for(lgX, sX)
    Xz = rows_for(lgZ, sZf)
    predX, gX = lgX.decode(sX)
    _, pwX = lgX.soft_decode(mX.syndromes(Dk))
    predZ, gZd, pwZd = decode_with_extras(lgZ, Xz, exs)
    print('production recomputed: F mismatches vs t60t %d; setup %.0fs' % (nmis, time.time() - t0), flush=True)
    sgX = SectorGraph(lgX)
    sgZ = SectorGraph(lgZ)
    J = JointDEM(pir, mX, mZ, lgX, lgZ, q)
    res = np.full((S, 6), np.nan)        # WX0 WX1 WZ0 WZ1 handled below; w0Zc w1Zc w0Xc w1Xc
    WX = np.zeros((S, 2))
    WZ = np.zeros((S, 2))
    cw = np.zeros((S, 4))
    memo = {}
    t1 = time.time()
    for i in range(S):
        kex = tuple((d.tobytes(), t, round(w, 6)) for d, t, w, x in exs[i])
        key = (Xx[i].tobytes(), Xz[i].tobytes(), kex, int(predZ[i]))
        v = memo.get(key)
        if v is None:
            wx = lgX.soft_weights(Xx[i])
            wz = soft_weights_t(lgZ, Xz[i], exs[i])
            w0, w1 = lgX.weights(Xx[i])
            cX = 0 if w0 <= w1 else 1
            _, keys = sgX.recover(Xx[i], cX)
            part = J.partners(keys or [], 'XZ')
            rz = cond_weights(sgZ, Xz[i], {(k[0], k[1], k[2]): p for k, p in part.items()}, exs[i])
            _, keysZ = sgZ.recover(Xz[i], int(predZ[i]), exs[i])
            partX = J.partners(keysZ or [], 'ZX')
            rx = cond_weights(sgX, Xx[i], {(k[0], k[1], k[2]): p for k, p in partX.items() if not k[3]})
            v = (wx[0], wx[1], wz[0], wz[1], rz[0], rz[1], rx[0], rx[1])
            memo[key] = v
        WX[i] = v[0:2]
        WZ[i] = v[2:4]
        cw[i] = v[4:8]
        if i % 2000 == 0:
            print('  %d/%d unique %d (%.0fs)' % (i, S, len(memo), time.time() - t1), flush=True)
    # XZ_hyb (an_corr3.py)
    out = {}
    for s, pp, W, w0c, w1c, g_db in (('X', predX, WX, cw[:, 2], cw[:, 3], gX), ('Z', predZ, WZ, cw[:, 0], cw[:, 1], gZd)):
        pc = (w1c < w0c).astype(np.uint8)
        gc = np.abs(w1c - w0c)
        gp = g_db * LN * np.where(pc == pp, 1, -1)
        Lm = lo(W[:, 0], W[:, 1], pc)
        out[s] = (pc, sig(Lm - (gc - gp)))
    pcX, hX = out['X']
    pcZ, hZ = out['Z']
    flipX = (pcX ^ predX).astype(np.uint8)
    flipZ = (pcZ ^ predZ).astype(np.uint8)
    F_D = fidelity(psi, a_prod ^ flipX, b_prod ^ flipZ)
    est_D = 0.75 * hX + hZ
    np.savez(outp + '.r2iD.npz', rows=rows.astype(np.int64), sel=sel.astype(np.int64), est_prod=est_p[sel],
             F_prod=z['F'][sel], est_D=est_D, F_D=F_D, flipX=flipX, flipZ=flipZ, thr=thr, n_unique=len(memo),
             nmis=nmis)
    bad0 = (1 - z['F'][sel]) > 1e-6
    bad1 = (1 - F_D) > 1e-6
    print('selected %d: decisions changed X %d Z %d; failures prod %d D %d (+%d -%d); %.0fs total' % (
        S, flipX.sum(), flipZ.sum(), bad0.sum(), bad1.sum(), (bad1 & ~bad0).sum(), (bad0 & ~bad1).sum(),
        time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
