"""Pass + growth of set 3 with the candidate Z-sector decoder (agent A_growth3).

Per chunk: the production pipeline of c25/growth3/src/g3run.py (same growth seed, so the same growth shots; X sector
XSplit, Z sector joint matching) and the candidate Z sector ZSplitT (split decoder with the t60t catalyst transients
on the pass side and the enumerated hand-over).  When a production growth npz of the chunk exists (training seeds),
its X decision is reused (recovered from its F and the recomputed production Z decision) instead of rerunning XSplit.

    python3 g3cand.py <design> <noise> <p> --tags TAG[,TAG..] --out DIR [--prod-npz-dir DIR] [--soft] [--work DIR]
    TAG = engine chunk path without extension (<dir>/<design>.<noise>.<p>.s<seed>), needs TAG.engine.json,
          TAG.jsonl(.gz) and the t60t npz TAG.jsonl.q<q>.npz

Output <out>/<design>.<noise>.<p>.s<seed>.cand.npz: idx, n_total, n_records, production fields (F, gX, gZ, gXu, Fu),
pass alone (F0, gX0, gZ0, pwX0, pwZ0), candidate Z (FZt, gZt, gZtu, FZtu, pwZt, predS-based FZs, has_ex), seed.
"""
import argparse
import glob
import json
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
G3SRC = os.environ.get('G3SRC') or next(p for p in ('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src',
                                                    '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src') if os.path.isdir(p))
sys.path.insert(0, G3SRC)
sys.path.insert(0, HERE)
import common as C  # noqa: E402


def setup_work(work):
    d = os.path.join(work, 'p%d' % os.getpid())
    os.makedirs(d, exist_ok=True)
    C.G3 = d                     # growth PIR files and temporary jsonl copies go here, not into the production tree
    C.TMP = os.path.join(d, 'tmp')
    return d


def chunk_info(tag):
    nt = int(json.load(open(tag + '.engine.json'))['agg']['shots'])
    npz = sorted(glob.glob(tag + '.jsonl.q*.npz'))
    q = re.search(r'\.jsonl\.q([0-9.e+-]+)\.npz$', npz[0]).group(1) if npz else None
    return nt, (npz[0] if npz else None), q


def batched(fn, n, *arrays, block=None, **kw):
    """Call fn on row blocks of the arrays (memory cap) and concatenate the outputs (tuple of arrays or of dicts of
    arrays, as the decoders return)."""
    block = block or int(os.environ.get('G3BLOCK', '6000'))
    outs = []
    for s0 in range(0, n, block):
        sl = slice(s0, min(n, s0 + block))
        args = [a[sl] if hasattr(a, 'shape') else a[sl] for a in arrays]
        kw2 = {k: (v[sl] if isinstance(v, list) else v) for k, v in kw.items()}
        outs.append(fn(*args, **kw2))
    if not outs:
        return fn(*arrays, **kw)
    res = []
    for j in range(len(outs[0])):
        if isinstance(outs[0][j], dict):
            dd = {}
            for k in outs[0][j]:
                dd[k] = np.concatenate([o[j][k] for o in outs])
            res.append(dd)
        else:
            res.append(np.concatenate([o[j] for o in outs]))
    return tuple(res)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('design')
    ap.add_argument('noise')
    ap.add_argument('p')
    ap.add_argument('--tags', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--prod-npz-dir', default=None, help='production growth npz dir (reuse its X decision)')
    ap.add_argument('--soft', action='store_true')
    ap.add_argument('--work', default=None)
    ap.add_argument('--limit', type=int, default=None)
    ap.add_argument('--jointx', action='store_true', help='also joint X matching class weights (held-out runs)')
    ap.add_argument('--jhyb', action='store_true', help='also the joint lift hybrid X decoder (jhyb_w.JHyb, pull none)')
    ap.add_argument('--rerun-x', action='store_true', help='rerun the X split even when a production npz exists')
    ap.add_argument('--wait', type=float, default=0.0, help='minutes to wait for each chunk (pass job still running)')
    a = ap.parse_args()
    setup_work(a.work or a.out)
    import g3run
    import passdec
    import sample
    from post.mirror import decode_gap
    from post.decoders import fidelity
    from post.liftgap import LiftGap2
    from post.liftgap_t import TransientExtras
    import zsplit_t
    os.makedirs(a.out, exist_ok=True)
    Ps = {}
    for tag in a.tags.split(','):
        t0 = time.time()
        while a.wait > 0 and time.time() - t0 < 60 * a.wait:
            ready = (os.path.exists(tag + '.jsonl.gz') and not os.path.exists(tag + '.jsonl')
                     and glob.glob(tag + '.jsonl.q*.npz') and os.path.exists(tag + '.engine.json'))
            if ready:
                break
            time.sleep(10)
        t0 = time.time()
        seed = C.seed_of(tag)
        nt, npz, q = chunk_info(tag)
        qf = float(q)
        if qf not in Ps:
            P = g3run.Point(a.design, a.noise, a.p, qf)
            mZ = P.A.m['Z']
            P.lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
            mg, sel = P.GD['Z']
            P.ZS = zsplit_t.ZSplitT(P.A, P.IM['Z'], mg, sel, P.oi, P.lgZ, None, soft=a.soft)
            mgx, selx = P.GD['X']
            P.XSW = zsplit_t.ZSplitT(P.A, P.IM['X'], mgx, selx, P.oi, P.A.m['X'].ilp, None, soft=False, sector='X')
            P.JX = None
            P.JH = None
            if a.jhyb:
                import jhyb_w
                from post.soft import pir_det_tags
                tags_ = pir_det_tags(P.pir)
                mxx = P.A.m['X']
                circx, _ = P.G.standalone_circuit('X')
                wit = [j for j, src in enumerate(mxx.det_src) if src[0] == 'pir' and ('WIT' in tags_[src[1]] or 'CPF' in tags_[src[1]])]
                IMx = P.IM['X']
                P.JH = jhyb_w.JHyb(mxx, circx, list(zip(IMx.final_cols.tolist(), IMx.g_cols.tolist())), mgx,
                                   drop_dets=mxx.flag_cols, constraint_dets=wit)
            if a.jointx:
                import joint
                from post.mirror import make_gap_matching
                P.JX = joint.JointModel(P.pir, P.G, P.q, oi=P.oi, growth=True, sectors='X')
                nbx = make_gap_matching(P.JX.m['X'], P.JX.m['X'].flag_cols)
                print('joint X matching: %d conflicting edges dropped' % nbx, flush=True)
            Ps[qf] = P
        P = Ps[qf]
        oi, G, A = P.oi, P.G, P.A
        jl, tmp = C.plain_jsonl(tag)
        try:
            A, sh = passdec.load_pass(P.pir, jl, P.q, A=P.A)
        finally:
            if tmp:
                os.remove(jl)
        idx = np.flatnonzero(sh['ok'])
        if a.limit:
            idx = idx[:a.limit]
        S = len(idx)
        D = sh['D'][idx]
        fx, fz, psi = sh['fx'][idx], sh['fz'][idx], sh['psi'][idx]
        mZl, mXl = oi.m_last(D, fx, fz)
        gseed = seed * 7 + 1
        det, obs = sample.sample_growth(P.G, fx, fz, gseed)
        I = sample.apply_refs(G, det, mZl, mXl)
        tm = dict(load_sim=time.time() - t0)
        # production Z sector: joint matching
        t1 = time.time()
        sz = P.JZ.syndromes('Z', D, I)
        pZ, gZ, WpZ = batched(lambda s_: zsplit_t.decode_gap_w(P.JZ.m['Z'], s_), S, sz)
        tm['z_prod'] = time.time() - t1
        b = (obs[:, 1] ^ pZ).astype(np.uint8)

        def handover(s):
            IM = P.IM[s]
            m = A.m[s]
            msyn = m.syndromes(D)
            if m.flag_cols:
                msyn[:, m.flag_cols] = 0
            gsyn = I[:, IM.sel].copy()
            iv = gsyn[:, IM.g_cols].copy()
            msyn[:, IM.final_cols] = iv
            gsyn[:, IM.g_cols] = 0
            return IM.infer(msyn, gsyn), iv
        out = dict(n_total=np.int64(nt), n_records=np.int64(len(sh['ok'])), idx=idx.astype(np.int32),
                   seed=np.int64(gseed), nfg=det.sum(axis=1).astype(np.int16), gZ=gZ, WpZ=WpZ)
        # production X sector: reuse (training) or rerun XSplit (held-out)
        prod = None
        if a.prod_npz_dir:
            f = os.path.join(a.prod_npz_dir, '%s.%s.%s.s%d.npz' % (a.design, a.noise, a.p, seed))
            if os.path.exists(f):
                prod = np.load(f)
        t1 = time.time()
        if (not a.rerun_x) and prod is not None and len(prod['F']) >= S and np.array_equal(prod['idx'][:S], idx):
            assert np.array_equal(prod['nfg'][:S], out['nfg']), 'growth samples differ from production'
            Fp = prod['F'][:S]
            F_a0 = fidelity(psi, np.zeros(S, np.uint8), b)
            F_a1 = fidelity(psi, np.ones(S, np.uint8), b)
            m0 = np.abs(F_a0 - Fp) < 1e-9
            m1 = np.abs(F_a1 - Fp) < 1e-9
            amb = m0 & m1
            bad = ~(m0 | m1)
            assert not bad.any(), ('production F not reproduced', int(bad.sum()))
            aX = np.where(m0, 0, 1).astype(np.uint8)
            aX[amb] = 0
            out.update(gX=prod['gX'][:S], gXu=prod['gXu'][:S], F=Fp, Fu=prod['Fu'][:S], n_amb=np.int64(amb.sum()))
            assert np.allclose(prod['gZ'][:S], gZ), 'production Z gap not reproduced'
            tm['x_reuse'] = time.time() - t1
        else:
            uX, ivX = handover('X')
            pX, gX, xinfo = batched(P.XSW.decode, S, D, I, uX, exs=[[] for _ in range(S)])
            if P.JX is not None:
                sxj = P.JX.syndromes('X', D, I)
                _, gXj, WjX = zsplit_t.decode_gap_w(P.JX.m['X'], sxj)
                out.update(WjX=WjX, gXj=gXj)
            out.update(WX=xinfo['W'], WXu=xinfo['Wu'], ovX=xinfo['overflow'])
            aX = (obs[:, 0] ^ pX).astype(np.uint8)
            F = fidelity(psi, aX, b) if S else np.zeros(0)
            Fu = fidelity(psi, (obs[:, 0] ^ xinfo['predu']).astype(np.uint8), b) if S else np.zeros(0)
            out.update(gX=gX, gXu=xinfo['gapu'], F=F, Fu=Fu, nvarX=xinfo['nvar'].astype(np.int16))
            tm['x_prod'] = time.time() - t1
        if P.JH is not None:
            t1 = time.time()
            IMx = P.IM['X']
            mxx = A.m['X']
            msx = mxx.syndromes(D)
            if mxx.flag_cols:
                msx[:, mxx.flag_cols] = 0
            gsx = I[:, IMx.sel].copy()
            msx[:, IMx.final_cols] = gsx[:, IMx.g_cols]
            gsx[:, IMx.g_cols] = 0
            pXh, gXh, hinfo = batched(P.JH.decode, S, msx, gsx)
            out.update(gXh=gXh, WXh=hinfo['W'], ovXh=hinfo['overflow'], obsX=obs[:, 0].astype(np.uint8))
            tm['x_jhyb'] = time.time() - t1
        out.update(psi=psi.astype(np.complex128), obsZ=obs[:, 1].astype(np.uint8), obsX=obs[:, 0].astype(np.uint8))
        # pass alone (production t60t npz of the chunk)
        if npz is not None:
            z = np.load(npz)
            if len(z['F']) == len(np.flatnonzero(sh['ok'])):
                out.update(F0=z['F'][:S], gX0=z['gX'][:S], gZ0=z['gZ'][:S], pwX0=z['pwX'][:S], pwZ0=z['pwZ'][:S])
        # candidate Z sector: split with transients
        t1 = time.time()
        TE = TransientExtras(P.pir, P.lgZ, A.m['Z'], P.q, kappa=0.2, scale=1.0)
        TE.fit(sh['D'][np.flatnonzero(sh['ok'])])
        P.ZS.TE = TE
        P.ZS.wcache = {}
        exs = [TE.extras(D[i]) for i in range(S)]
        tm['extras'] = time.time() - t1
        t1 = time.time()
        uZ, ivZ = handover('Z')
        pZt, gZt, zinfo = batched(P.ZS.decode, S, D, I, uZ, exs=exs)
        tm['z_cand'] = time.time() - t1
        bt = (obs[:, 1] ^ pZt).astype(np.uint8)
        btu = (obs[:, 1] ^ zinfo['predu']).astype(np.uint8)
        out.update(WtZ=zinfo['W'], WtuZ=zinfo['Wu'], obsZ=obs[:, 1].astype(np.uint8), aX=aX)
        out.update(FZt=fidelity(psi, aX, bt) if S else np.zeros(0), gZt=gZt, gZtu=zinfo['gapu'],
                   FZtu=fidelity(psi, aX, btu) if S else np.zeros(0), has_ex=zinfo['has_ex'],
                   nvarZ=zinfo['nvar'].astype(np.int16), ovZ=zinfo['overflow'])
        if 'pw' in zinfo:
            bs = (obs[:, 1] ^ zinfo['predS']).astype(np.uint8)
            out.update(pwZt=zinfo['pw'], FZs=fidelity(psi, aX, bs) if S else np.zeros(0))
        base = os.path.join(a.out, '%s.%s.%s.s%d.cand.npz' % (a.design, a.noise, a.p, seed))
        np.savez_compressed(base, **out)
        fail = lambda F_: int((1 - F_ > 1e-6).sum())  # noqa: E731
        tm['total'] = time.time() - t0
        r = dict(tag=os.path.basename(tag), n_total=nt, n_ok=S, fails_prod=fail(out['F']), fails_cand=fail(out['FZt']),
                 z_dec_changed=int((pZt != pZ).sum()), ex_frac=float(zinfo['has_ex'].mean()) if S else 0.0,
                 seconds={k: round(v, 1) for k, v in tm.items()})
        print(json.dumps(r), flush=True)


if __name__ == '__main__':
    main()
