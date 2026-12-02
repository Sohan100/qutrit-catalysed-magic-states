"""R5G_set3a: D's XZ_hyb correlated decoding on the set-3a pass (Steane catalyst, production decoder t60b).
Port of R2I's D stage (R4V_verify/code/r2i_d.py, D_outer's corrdec.py and jdem.py): applied to the production-accepted
shots of a chunk whose production score est = 0.75 pwX + pwZ (t60b npz) is >= thr.  Differences from r2i_d.py: the
production acceptance is the qudit rule of the Steane catalyst (post/softcat_q.py via SoftAnalyzer.qrule), and t60b
has no catalyst transients, so the Z extras are empty and the production Z decision is the matching decision.
D's decisions are applied relative to the production LiftGap2 decision (the output is flipped in a sector exactly
when D's conditional decision differs from it), so F is exact.  Identical (X row, Z row) keys are decoded once.

    python r5g_d.py <tag[::outprefix]> <pir> <q> <thr>      -> <outprefix>.r5gD.npz
"""
import os
for _v in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ.setdefault(_v, "1")
import glob
import sys
import time

import numpy as np


def _first(*ps):
    for p in ps:
        if p and os.path.isdir(p):
            return p
    return None


HOME = os.path.expanduser('~')
HERE = os.path.dirname(os.path.abspath(__file__))
PROTO = _first('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim', HOME + '/mnt/qcat/root/home/claude/work/protosim')
DCODE = _first('@QCAT_ROOT@/data/D_outer/code', '@QCAT_ROOT@/data/R4V_verify/dcode', HOME + '/mnt/qcat/data/R4V_verify/dcode')
R2J = _first('@QCAT_ROOT@/data/R2J_steane/code', '@QCAT_ROOT@/data/R2J_steane/code', HOME + '/mnt/qcat/data/R2J_steane/code')
os.environ['PROTOSIM'] = PROTO
for _p in (PROTO, R2J, DCODE):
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
    if os.path.exists(outp + '.r5gD.npz'):
        return
    t0 = time.time()
    from post.soft import SoftAnalyzer
    from post.liftgap import LiftGap2
    from post.liftgap_t import decode_with_extras, rows_for
    from post.liftgap_t import soft_weights as soft_weights_t
    from post.decoders import fidelity
    from shots import load_rows
    from corrdec import SectorGraph, cond_weights
    from jdem import JointDEM
    A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=q, rej_mode='mark')
    assert A.qrule is not None, 'not a Steane-catalyst PIR'
    mX, mZ = A.m['X'], A.m['Z']
    lgX = mX.ilp
    lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
    sf = tag + '.jsonl' if os.path.exists(tag + '.jsonl') else tag + '.jsonl.gz'
    r = load_rows(sf, A.ndet, len(A.outer['data_ids']))
    D = r['D']
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    psok = ~D[:, ps].any(axis=1)
    catok, Mfin = A.qrule.accept(D, r['fin'])
    ok = psok & catok & (A.qrule.lam(Mfin) == 1)
    idx = np.flatnonzero(ok)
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
    a_prod = dec['a'][rows].astype(np.uint8)
    b_prod = dec['b'][rows].astype(np.uint8)          # t60b: Z decision of matching
    psi = r['psi'][rows]
    F_prod = fidelity(psi, a_prod, b_prod)
    nmis = int(np.sum(np.abs(F_prod - z['F'][sel]) > 1e-9))
    exs = [[] for _ in range(S)]
    sX = mX.syndromes(Dk)
    sZf = mZ.syndromes(Dk)
    if mX.flag_cols:
        sX[:, mX.flag_cols] = 0
    if mZ.flag_cols:
        sZf[:, mZ.flag_cols] = 0
    Xx = rows_for(lgX, sX)
    Xz = rows_for(lgZ, sZf)
    predX, gX = lgX.decode(sX)
    predZ, gZd, pwZd = decode_with_extras(lgZ, Xz, exs) if S else (np.zeros(0, np.uint8), np.zeros(0), np.zeros(0))
    print('production recomputed: F mismatches vs t60b %d; setup %.0fs' % (nmis, time.time() - t0), flush=True)
    sgX = SectorGraph(lgX)
    sgZ = SectorGraph(lgZ)
    J = JointDEM(pir, mX, mZ, lgX, lgZ, q)
    print('joint DEM %.0fs' % (time.time() - t0), flush=True)
    WX = np.zeros((S, 2))
    WZ = np.zeros((S, 2))
    cw = np.zeros((S, 4))
    memo = {}
    t1 = time.time()
    for i in range(S):
        key = (Xx[i].tobytes(), Xz[i].tobytes(), int(predZ[i]))
        v = memo.get(key)
        if v is None:
            wx = lgX.soft_weights(Xx[i])
            wz = soft_weights_t(lgZ, Xz[i], [])
            w0, w1 = lgX.weights(Xx[i])
            cX = 0 if w0 <= w1 else 1
            _, keys = sgX.recover(Xx[i], cX)
            part = J.partners(keys or [], 'XZ')
            rz = cond_weights(sgZ, Xz[i], {(k[0], k[1], k[2]): p for k, p in part.items()}, [])
            _, keysZ = sgZ.recover(Xz[i], int(predZ[i]), [])
            partX = J.partners(keysZ or [], 'ZX')
            rx = cond_weights(sgX, Xx[i], {(k[0], k[1], k[2]): p for k, p in partX.items() if not k[3]})
            v = (wx[0], wx[1], wz[0], wz[1], rz[0], rz[1], rx[0], rx[1])
            memo[key] = v
        WX[i] = v[0:2]
        WZ[i] = v[2:4]
        cw[i] = v[4:8]
        if i % 2000 == 0:
            print('  %d/%d unique %d (%.0fs)' % (i, S, len(memo), time.time() - t1), flush=True)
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
    F_D = fidelity(psi, a_prod ^ flipX, b_prod ^ flipZ) if S else np.zeros(0)
    est_D = 0.75 * hX + hZ
    np.savez(outp + '.r5gD.npz', rows=rows.astype(np.int64), sel=sel.astype(np.int64), est_prod=est_p[sel],
             F_prod=z['F'][sel], est_D=est_D, F_D=F_D, flipX=flipX, flipZ=flipZ, thr=thr, n_unique=len(memo),
             nmis=nmis)
    bad0 = (1 - z['F'][sel]) > 1e-6
    bad1 = (1 - F_D) > 1e-6
    print('selected %d: decisions changed X %d Z %d; failures prod %d D %d (+%d -%d); moved below 1e-7: %d; %.0fs total' % (
        S, flipX.sum(), flipZ.sum(), bad0.sum(), bad1.sum(), (bad1 & ~bad0).sum(), (bad0 & ~bad1).sum(),
        int((est_D < 1e-7).sum()), time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
