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
sys.path.insert(0, os.path.normpath(os.path.join(HERE, '..', 'C')))
import common as C  # noqa: E402
# R2M_deep: E's real-time-correction circuits (rx) use the outer code and growth geometry of their parent design
PIRDIR = os.environ.get('R2M_PIRDIR') or os.path.normpath(os.path.join(HERE, '..', '..', 'pir'))
for _d, _n in (('dev18jrx', 'SI1000'), ('dev22jrx', 'SD6'), ('dev17lrx', 'SI1000'), ('dev22qrx', 'SD6')):
    C.DESIGNS[_d] = (_n, 't60t', C.DESIGNS[_d[:-2]][2])
_pir_orig = C.pir_path
C.pir_path = lambda name, noise, p: (os.path.join(PIRDIR, '%s_%s_%s.pir' % (name, noise, p)) if name.endswith('rx')
                                     else _pir_orig(name, noise, p))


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




def lean_load(A, path):
    """SoftAnalyzer.load (policy tl2s, per-check catalyst rule) streamed line by line, plus the final catalyst strings:
    the same rows, order and ok flags with a much lower memory peak (cloud OOM)."""
    import json as _json
    dets, fxs, fzs, psis, fins, oks, nfs = [], [], [], [], [], [], []
    nrows = 0
    nd = len(A.outer['data_ids'])
    with open(path) as fh:
        for line in fh:
            nrows += 1
            d = _json.loads(line)
            if d.get('st') not in ('accepted', 'completed') or 'fin' not in d:
                continue
            dets.append(np.asarray(d.get('det', []), dtype=np.int32))
            fxs.append(np.frombuffer(d['fx'].encode(), dtype=np.uint8) - 48 if isinstance(d['fx'], str) else np.asarray(d['fx'], np.uint8))
            fzs.append(np.frombuffer(d['fz'].encode(), dtype=np.uint8) - 48 if isinstance(d['fz'], str) else np.asarray(d['fz'], np.uint8))
            p_ = d['psi']
            psis.append((p_[0] + 1j * p_[1], p_[2] + 1j * p_[3]))
            fins.append(d['fin'])
            oks.append(d.get('fs0') == 1 and d.get('lam') == 1)
            nfs.append(d.get('nf', -1))
    S = len(dets)
    D = np.zeros((S, A.ndet), dtype=np.uint8)
    for i, dd in enumerate(dets):
        D[i, dd] = 1
    del dets
    fx = np.array(fxs, dtype=np.uint8).reshape(S, nd); fz = np.array(fzs, dtype=np.uint8).reshape(S, nd)
    psi = np.array(psis, dtype=complex).reshape(S, 2)
    ok = np.array(oks, dtype=bool)
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    if S:
        ok &= ~(D[:, ps].any(axis=1))
        assert A.policy == 'tl2s' and A.qrule is None
        lam, syn0 = A.catfinal.decode(fins, correct=False)
        ok = (lam == 1) & syn0 & A.cser.accept_matrix2(D) & ~(D[:, ps].any(axis=1))
    return dict(D=D, fx=fx, fz=fz, psi=psi, ok=ok, nf=np.array(nfs), rows=nrows), fins


def growth_block(P, A, D, fx, fz, psi, gseed, exs, want_x=True, prod=None):
    """Growth of S pass shots with their final frames, production joint decoders and the candidate ZT (split with
    the per-shot pass-side Z extras exs).  Returns a dict of per-shot arrays."""
    from post.mirror import decode_gap  # noqa: F401
    from post.decoders import fidelity
    import sample
    import zsplit_t
    oi, G = P.oi, P.G
    S = D.shape[0]
    out = {}
    if S == 0:
        return out
    mZl, mXl = oi.m_last(D, fx, fz)
    det, obs = sample.sample_growth(P.G, fx, fz, gseed)
    I = sample.apply_refs(G, det, mZl, mXl)
    sz = P.JZ.syndromes('Z', D, I)
    pZ, gZ, WpZ = batched(lambda s_: zsplit_t.decode_gap_w(P.JZ.m['Z'], s_), S, sz)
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
    if prod is not None:
        # production growth npz of the same chunk (same growth seed): reuse its X decision (recovered from its F)
        assert np.array_equal(prod['nfg'][:S], det.sum(axis=1)), 'growth samples differ from production'
        assert np.allclose(prod['gZ'][:S], gZ), 'production Z gap not reproduced'
        Fp = prod['F'][:S]
        F_a0 = fidelity(psi, np.zeros(S, np.uint8), b)
        F_a1 = fidelity(psi, np.ones(S, np.uint8), b)
        m0 = np.abs(F_a0 - Fp) < 1e-9
        m1 = np.abs(F_a1 - Fp) < 1e-9
        assert not (~(m0 | m1)).any(), 'production F not reproduced'
        aX = np.where(m0, 0, 1).astype(np.uint8)
        F = Fp.copy()
        gX = prod['gX'][:S]
        xinfo = dict(gapu=prod['gXu'][:S], W=np.full((S, 2), np.nan), overflow=np.zeros(S, bool),
                     nvar=prod['nvarX'][:S] if 'nvarX' in prod.files else np.zeros(S, np.int16))
    else:
        uX, ivX = handover('X')
        pX, gX, xinfo = batched(P.XSW.decode, S, D, I, uX, exs=[[] for _ in range(S)])
        aX = (obs[:, 0] ^ pX).astype(np.uint8)
        F = fidelity(psi, aX, b)
    uZ, ivZ = handover('Z')
    pZt, gZt, zinfo = batched(P.ZS.decode, S, D, I, uZ, exs=exs)
    bt = (obs[:, 1] ^ pZt).astype(np.uint8)
    out.update(nfg=det.sum(axis=1).astype(np.int16), gZ=gZ, WpZ=WpZ, gX=gX, gXu=xinfo['gapu'], WX=xinfo['W'],
               ovX=xinfo['overflow'], nvarX=xinfo['nvar'].astype(np.int16), F=F, aX=aX, obsZ=obs[:, 1].astype(np.uint8),
               obsX=obs[:, 0].astype(np.uint8), psi=psi.astype(np.complex128), WtZ=zinfo['W'], WtuZ=zinfo['Wu'],
               FZt=fidelity(psi, aX, bt), gZt=gZt, gZtu=zinfo['gapu'], has_ex=zinfo['has_ex'],
               nvarZ=zinfo['nvar'].astype(np.int16), ovZ=zinfo['overflow'], nuZ=uZ.sum(axis=1).astype(np.int16))
    # pass-side LiftGap2 overflow of the Z mirror on the u variant (ZT falls back to the production weights there)
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('design')
    ap.add_argument('noise')
    ap.add_argument('p')
    ap.add_argument('--tags', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--work', default=None)
    ap.add_argument('--limit', type=int, default=None)
    ap.add_argument('--wait', type=float, default=0.0)
    ap.add_argument('--cand', action='store_true', help='also grow the shots recovered by the catalyst rule v3 '
                    '(TAG.cand.npz of C_catrule/candidate.py), with its dephasing extras on the pass side of ZT')
    ap.add_argument('--qrec', type=float, default=2e-2)
    ap.add_argument('--prod-npz-dir', default=None, help='production growth npz dir: reuse its X decision')
    ap.add_argument('--cand-dir', default=None, help='directory of the cand npz (default: next to the tag)')
    a = ap.parse_args()
    setup_work(a.work or a.out)
    import g3run
    import passdec
    from post.liftgap import LiftGap2
    from post.liftgap_t import TransientExtras
    import zsplit_t
    os.makedirs(a.out, exist_ok=True)
    Ps = {}
    for tag in a.tags.split(','):
        t0 = time.time()
        while a.wait > 0 and time.time() - t0 < 60 * a.wait:
            ready = (os.path.exists(tag + '.jsonl.gz') and not os.path.exists(tag + '.jsonl')
                     and glob.glob(tag + '.jsonl.q*.npz') and os.path.exists(tag + '.engine.json')
                     and (not a.cand or a.cand_dir or os.path.exists(tag + '.cand.npz')))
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
            P.ZS = zsplit_t.ZSplitT(P.A, P.IM['Z'], mg, sel, P.oi, P.lgZ, None, soft=False)
            mgx, selx = P.GD['X']
            P.XSW = zsplit_t.ZSplitT(P.A, P.IM['X'], mgx, selx, P.oi, P.A.m['X'].ilp, None, soft=False, sector='X')
            Ps[qf] = P
            print('models built (%.0fs)' % (time.time() - t0), flush=True)
        P = Ps[qf]
        A = P.A
        jl, tmp = C.plain_jsonl(tag)
        try:
            A = P.A
            sh, fin = lean_load(A, jl)
        finally:
            if tmp:
                os.remove(jl)
        idx = np.flatnonzero(sh['ok'])
        if a.limit:
            idx = idx[:a.limit]
        S = len(idx)
        D = sh['D'][idx]
        tm = dict(load=time.time() - t0)
        TE = TransientExtras(P.pir, P.lgZ, A.m['Z'], P.q, kappa=0.2, scale=1.0)
        TE.fit(sh['D'][np.flatnonzero(sh['ok'])])
        P.ZS.TE = TE
        P.ZS.wcache = {}
        exs = [TE.extras(D[i]) for i in range(S)]
        t1 = time.time()
        prod = None
        if a.prod_npz_dir:
            f_ = os.path.join(a.prod_npz_dir, '%s.%s.%s.s%d.npz' % (a.design, a.noise, a.p, seed))
            if os.path.exists(f_):
                prod = np.load(f_)
                if not (len(prod['F']) >= S and np.array_equal(prod['idx'][:S], idx)):
                    prod = None
        res = growth_block(P, A, D, sh['fx'][idx], sh['fz'][idx], sh['psi'][idx], seed * 7 + 1, exs, prod=prod)
        tm['x_reused'] = float(prod is not None)
        tm['prod'] = time.time() - t1
        out = dict(n_total=np.int64(nt), n_records=np.int64(len(sh['ok'])), idx=idx.astype(np.int32),
                   seed=np.int64(seed * 7 + 1), **res)
        if npz is not None:
            z = np.load(npz)
            if len(z['F']) == len(np.flatnonzero(sh['ok'])):
                out.update(F0=z['F'][:S], gX0=z['gX'][:S], gZ0=z['gZ'][:S], pwX0=z['pwX'][:S], pwZ0=z['pwZ'][:S])
        nrec = 0
        if a.cand:
            t1 = time.time()
            c = np.load(os.path.join(a.cand_dir, os.path.basename(tag) + '.cand.npz') if a.cand_dir else tag + '.cand.npz')
            rec = c['idx_rec'] if 'idx_rec' in c.files else np.zeros(0, np.int64)
            if a.limit:
                rec = rec[:max(1, a.limit // 5)]
            nrec = len(rec)
            if nrec:
                from catpost import CatPosterior
                CP = CatPosterior(P.pir, P.lgZ, A.m['Z'], P.q, catfinal=A.catfinal, kappa_m=0.5, max_missing=2,
                                  max_resid=0)
                Dall = sh['D']
                ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
                psok = ~Dall[:, ps].any(axis=1)
                lam_raw, syn0 = A.catfinal.decode(fin, correct=False)
                tl2 = A.cser.accept_matrix2(Dall)
                okC = psok & tl2 & syn0 & (lam_raw == 1)
                CP.fit(Dall[okC])
                rexs = []
                for i in rec:
                    inf = CP.explain2(Dall[i], fin[i], bool(syn0[i]), int(lam_raw[i]))
                    rexs.append(inf['extras'] if inf is not None else [])
                Dr = Dall[rec]
                P.ZS.wcache = {}
                rres = growth_block(P, A, Dr, sh['fx'][rec], sh['fz'][rec], sh['psi'][rec], seed * 7 + 5, rexs)
                for k_, v_ in rres.items():
                    out['r_' + k_] = v_
                out.update(r_idx=rec.astype(np.int32), r_est_cat=c['est_cat'][:nrec], r_pwX=c['pwX'][:nrec],
                           r_pwZ=c['pwZ'][:nrec], r_F0=c['F'][:nrec], r_seed=np.int64(seed * 7 + 5))
            tm['rec'] = time.time() - t1
        base = os.path.join(a.out, '%s.%s.%s.s%d.g3m.npz' % (a.design, a.noise, a.p, seed))
        np.savez_compressed(base, **out)
        fail = lambda F_: int((1 - F_ > 1e-6).sum())  # noqa: E731
        tm['total'] = time.time() - t0
        r = dict(tag=os.path.basename(tag), n_total=nt, n_ok=S, n_rec=nrec, fails_prod=fail(out['F']),
                 fails_ZT=fail(out['FZt']), ovZ=int(out['ovZ'].sum()), ovX=int(out['ovX'].sum()),
                 fails_ovZ_prod=fail(out['F'][out['ovZ'].astype(bool)]),
                 r_fails_prod=(fail(out['r_F']) if nrec else 0), r_fails_ZT=(fail(out['r_FZt']) if nrec else 0),
                 seconds={k: round(v, 1) for k, v in tm.items()})
        print(json.dumps(r), flush=True)


if __name__ == '__main__':
    main()
