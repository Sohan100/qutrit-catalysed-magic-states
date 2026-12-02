"""R6A_decide copy of R3G_gapcap/code/ppgap2.py (cloud version, md5 47d9f885).  Only change: Models builds R2L's
growthv.GrowthV placement when STACK_GROWTH=off2d|off2 (as R4V stack/stage_impl.py does for the campaign growth),
and the zero-noise sampling model when R3G_ZERO_NOISE=1 or R2I_ZERO_NOISE=1.

R3G_gapcap (fast version for held-out chunks): per-shot pass-part gaps of the set-3b pass with growth (decoder study round 3, agent G).

For every shot of a chunk that the growth decoders saw (production set, and optionally C's recovered set) this
recomputes the growth sample exactly as the run that produced the reference npz did (same stim seeds), and the
pass part of the split decoders of c25/growth3 at a few legal hand-over choices, per sector:

  T  FINAL = the pass's ideal final round (oracle, only to validate against the production gX0 / gZ0)
  0  FINAL = 0: the last noisy round taken as exact (pass detectors only, no growth information)
  I  FINAL = I_t (the growth's first record of each old S check xor m_last), no hand-over correction
  u  FINAL = I_t xor u_t (u = interface.InterfaceMatcher hand-over, the J = u variant of the split decoders)

Pass part = production LiftGap2 of the sector's mirror (X: A.m['X'].ilp with lambda; Z: LiftGap2 with the per-shot
transient extras of post/liftgap_t.py, or C's posterior extras for recovered shots).  Output per variant v and
sector s: W<v><s> (S, 2) class weights (nats, class = the mirror observable value), and the recomputed joint Z
matching gap gZj (sample check against the reference npz).

    python3 ppgap.py <tag> <pir> <q> <noise> <mode A|R> <ref npz> <out npz> [--rec] [--limit N]
mode A: growth sampled as c25/growth3 g3run.py and A's g3cand.py (one call, stim batches of 4096, seed*7+1);
mode R: as R2I stage_impl.py (blocks of 4096 shots, seed (seed*7+1 + 1000 b), recovered set seed*7+3).
"""
import argparse
import gzip
import json
import math
import os
import re
import sys
import time

import numpy as np

def _first(*ps):
    for p in ps:
        if p and os.path.isdir(p):
            return p
    return None


_H = os.path.expanduser('~/mnt/qcat')
G3SRC = _first('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src', _H + '/root/tmp/claude-0/scratch/c25/growth3/src')
PROTO = _first('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim', _H + '/root/home/claude/work/protosim')
CCODE = _first('@QCAT_ROOT@/data/C_catrule/code', '@QCAT_ROOT@/data/C_catrule/code', _H + '/data/C_catrule/code')
ACODE = _first('@QCAT_ROOT@/data/A_growth3/code', '@QCAT_ROOT@/data/A_growth3/code', _H + '/data/A_growth3/code')
for _p in (PROTO, G3SRC, ACODE, CCODE):
    if _p not in sys.path:
        sys.path.insert(0, _p)
LN10 = math.log(10.0)
QREC = 2e-2
CAP = 1e-2


def seed_of(tag):
    return int(re.search(r'\.s(\d+)$', tag).group(1))


def stream_rows(path, ndet, nout):
    """Completed rows (as shots.load_rows) without keeping the json dicts."""
    op = gzip.open if path.endswith('.gz') else open
    Dl, fxl, fzl, psil, fin = [], [], [], [], []
    with op(path, 'rt') as fh:
        for l in fh:
            d = json.loads(l)
            if d.get('st') not in ('accepted', 'completed') or 'fin' not in d:
                continue
            Dl.append(np.array(d.get('det', []), dtype=np.int32))
            fxl.append(np.frombuffer(d['fx'].encode(), dtype=np.uint8) - 48 if isinstance(d['fx'], str)
                       else np.array(d['fx'], dtype=np.uint8))
            fzl.append(np.frombuffer(d['fz'].encode(), dtype=np.uint8) - 48 if isinstance(d['fz'], str)
                       else np.array(d['fz'], dtype=np.uint8))
            p = d['psi']
            psil.append((p[0] + 1j * p[1], p[2] + 1j * p[3]))
            fin.append(d['fin'])
    S = len(Dl)
    D = np.zeros((S, ndet), dtype=np.uint8)
    for i, dd in enumerate(Dl):
        if len(dd):
            D[i, dd] = 1
    return dict(D=D, fx=np.array(fxl, dtype=np.uint8).reshape(S, nout), fz=np.array(fzl, dtype=np.uint8).reshape(S, nout),
                psi=np.array(psil, dtype=complex).reshape(S, 2), fin=fin)


def sample_block(G, sc, fx, fz, stim_seed):
    """sample.sample_growth for one stim batch of 4096 with an explicit stim seed."""
    import stim
    B = 4096
    n = fx.shape[0]
    nS = G.R0 * G.C0
    sim = stim.FlipSimulator(batch_size=B, disable_stabilizer_randomization=True, num_qubits=G.nq_local,
                             seed=int(stim_seed))
    sim.do(G.prep)
    mx = np.zeros((nS, B), dtype=np.bool_)
    mz = np.zeros((nS, B), dtype=np.bool_)
    mx[:, :n] = fx.T.astype(bool)
    mz[:, :n] = fz.T.astype(bool)
    if mx.any():
        sim.broadcast_pauli_errors(pauli='X', mask=mx)
    if mz.any():
        sim.broadcast_pauli_errors(pauli='Z', mask=mz)
    sim.do(sc)
    d = sim.get_detector_flips()
    o = sim.get_observable_flips()
    return d[:, :n].T.astype(np.uint8), o[:, :n].T.astype(np.uint8)


def units(S, gseed, layout):
    """Sampling units of a chunk: list of (start, stop, stim seed).  layout None: one sample_growth call over all
    shots (g3run / g3cand); layout GB: R2I stage_impl blocks of GB shots with seed gseed + 1000 b, each one
    sample_growth call (stim batches of 4096 inside)."""
    out = []
    if layout is None:
        for k, s0 in enumerate(range(0, S, 4096)):
            out.append((s0, min(S, s0 + 4096), gseed * 1000003 + k))
        return out
    for b, b0 in enumerate(range(0, S, layout)):
        b1 = min(S, b0 + layout)
        for k, s0 in enumerate(range(b0, b1, 4096)):
            out.append((s0, min(b1, s0 + 4096), (gseed + 1000 * b) * 1000003 + k))
    return out


def detect_layout(G, sc, fx, fz, gseed, ref_obs, cands=(4096, 8192, 2048, None), nunits=3):
    """The layout whose first units reproduce the reference observable flips (obs 1 = Xbar of the growth)."""
    S = fx.shape[0]
    for lay in cands:
        ok = True
        for (a, b, sd) in units(S, gseed, lay)[:nunits]:
            _, obs = sample_block(G, sc, fx[a:b], fz[a:b], sd)
            if not np.array_equal(obs[:, 1], ref_obs[a:b]):
                ok = False
                break
        if ok:
            return lay
    return 'none'


class Models:
    def __init__(self, pir, q, noise, p, work, joint_check=True):
        import common as C
        d = os.path.join(work, 'p%d' % os.getpid())
        os.makedirs(d, exist_ok=True)
        C.G3 = d
        C.TMP = os.path.join(d, 'tmp')
        self.C = C
        import growth
        import interface
        import passdec
        import sample
        from post.liftgap import LiftGap2
        self.pir, self.q = pir, float(q)
        self.oi = C.OuterInfo(pir)
        zero = os.environ.get('R3G_ZERO_NOISE') == '1' or os.environ.get('R2I_ZERO_NOISE') == '1'
        var = os.environ.get('STACK_GROWTH', 'base')
        self.var = var
        if var == 'base':
            self.G = growth.Growth(self.oi.R, self.oi.C, 15, 5, noise, float(p))
            self.Gs = (growth.Growth(self.oi.R, self.oi.C, 15, 5, noise, float(p), zero_noise=True) if zero else self.G)
        else:
            # R6A: the campaign's growth placement (R4V stack/stage_impl.py GrowthModels, R2L's growthv.GrowthV)
            r2l = _first('@QCAT_ROOT@/data/R2L_growth/code', '@QCAT_ROOT@/data/R2L_growth/code',
                         os.path.expanduser('~/mnt/qcat/data/R2L_growth/code'))
            if r2l not in sys.path:
                sys.path.insert(0, r2l)
            import growthv
            kw = {'off2d': dict(place='off2', init='diag'), 'off2': dict(place='off2')}[var]
            self.G = growthv.GrowthV(self.oi.R, self.oi.C, 15, 5, noise, float(p), **kw)
            self.Gs = (growthv.GrowthV(self.oi.R, self.oi.C, 15, 5, noise, float(p), zero_noise=True, **kw)
                       if zero else self.G)
            print('growth placement', var, kw, 'zero_noise' if zero else '', flush=True)
        self.sc = sample._circ(self.Gs)
        self.A = passdec.make_analyzer(pir, self.q)
        self.IM = {s: interface.InterfaceMatcher(s, self.A.m[s], self.G, self.oi) for s in 'XZ'}
        mZ = self.A.m['Z']
        self.lg = {'X': self.A.m['X'].ilp, 'Z': LiftGap2(mZ, drop_dets=mZ.flag_cols)}
        self.JZ = None
        if joint_check:
            import joint
            from post.mirror import make_gap_matching
            self.JZ = joint.JointModel(pir, self.G, self.q, oi=self.oi, growth=True, sectors='Z')
            assert make_gap_matching(self.JZ.m['Z'], self.JZ.m['Z'].flag_cols) == 0
        self.A2 = None

    def lgX_rec(self):
        # recovered shots: X sector with C's lambda prior (R2I stage_impl xsw2)
        if self.A2 is None:
            import passdec
            self.A2 = passdec.make_analyzer(self.pir, QREC)
        return self.A2.m['X'].ilp

    def handover(self, s, D, I):
        IM = self.IM[s]
        m = self.A.m[s]
        msyn = m.syndromes(D)
        if m.flag_cols:
            msyn[:, m.flag_cols] = 0
        gsyn = I[:, IM.sel].copy()
        iv = gsyn[:, IM.g_cols].copy()
        msyn[:, IM.final_cols] = iv
        gsyn[:, IM.g_cols] = 0
        return IM.infer(msyn, gsyn), iv


def pass_weights(lg, m, IM, D, final_vals, exs=None):
    """Class weights (S, 2) of the pass part with the FINAL columns of the sector set to final_vals (None: the
    observed FINAL detectors, i.e. the ideal round)."""
    import xsplit
    from post.liftgap_t import gap_weights
    from post.liftgap import INF
    S = D.shape[0]
    msyn = m.syndromes(D)
    if m.flag_cols:
        msyn[:, m.flag_cols] = 0
    if final_vals is not None:
        msyn[:, IM.final_cols] = final_vals
    cols = list(lg.regs) + ([lg.lam] if lg.lam is not None else [])
    Xp = msyn[:, cols]
    if lg.lam is None:
        Xp = np.concatenate([Xp, np.zeros((S, 1), dtype=np.uint8)], axis=1)
    Xp = np.ascontiguousarray(Xp)
    W = np.full((S, 2), INF)
    over = np.zeros(S, dtype=bool)
    hasx = np.zeros(S, dtype=bool) if exs is None else np.array([len(e) > 0 for e in exs], dtype=bool)
    plain = np.flatnonzero(~hasx)
    if len(plain):
        Xu, inv = np.unique(Xp[plain], axis=0, return_inverse=True)
        inv = np.asarray(inv).reshape(-1)
        wpu, overu = xsplit._batch_weights(Xu.astype(np.uint8), lg.nr, lg.lam is not None, lg.Dp, lg.DB, lg.C,
                                           lg.Hdet, lg.Hlen, lg.Ht, lg.Hw, lg.maxn)
        W[plain] = wpu[inv]
        over[plain] = overu[inv]
    for i in np.flatnonzero(hasx):
        if len(np.flatnonzero(Xp[i, :lg.nr])) > lg.maxn:
            over[i] = True
            continue
        W[i] = gap_weights(lg, Xp[i], exs[i])
    return W, over


def gap_db(W, over=None):
    from post.liftgap import INF
    lo, hi = W.min(axis=1), W.max(axis=1)
    g = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
    if over is not None:
        g[over] = 0.0
    return g


_MODELS = {}


def run(tag, pir, q, noise, mode, ref, out, rec=False, limit=0, work=None, p='0.001', variant='u'):
    t0 = time.time()
    import sample
    from post.liftgap_t import TransientExtras
    work = work or os.path.join(os.path.dirname(out), 'work')
    key = (pir, float(q), rec)
    M = _MODELS.get(key)
    if M is None:
        _MODELS.clear()
        M = Models(pir, q, noise, p, work)
        _MODELS[key] = M
    A = M.A
    nout = len(A.outer['data_ids'])
    jl = tag + '.jsonl' if os.path.exists(tag + '.jsonl') else tag + '.jsonl.gz'
    r = stream_rows(jl, A.ndet, nout)
    D = r['D']
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    psok = ~D[:, ps].any(axis=1)
    lam_raw, syn0 = A.catfinal.decode(r['fin'], correct=False)
    tl2 = A.cser.accept_matrix2(D)
    ok = psok & tl2 & syn0 & (lam_raw == 1)
    z = np.load(ref)
    seed = seed_of(tag)
    TE = TransientExtras(pir, M.lg['Z'], A.m['Z'], M.q, kappa=0.2, scale=1.0)
    TE.fit(D[ok])
    if not rec:
        idx = np.flatnonzero(ok)
        ridx = z['p_idx'] if 'p_idx' in z.files else z['idx']
        assert np.array_equal(ridx[:len(idx)] if limit else ridx, idx[:len(ridx)] if limit else idx), 'idx differs'
        gseed = seed * 7 + 1
        exs_all = None
        lgX = M.lg['X']
    else:
        from catpost import CatPosterior
        cz = np.load(ref.replace('.r2iG.npz', '.r2iC.npz'))
        recv = cz['idx_rec']
        CP = CatPosterior(pir, M.lg['Z'], A.m['Z'], M.q, catfinal=A.catfinal, kappa_m=0.5, max_missing=2, max_resid=0)
        CP.fit(D[ok])
        keep, exs_all = [], []
        for i in recv:
            inf = CP.explain2(D[i], r['fin'][i], bool(syn0[i]), int(lam_raw[i]))
            if inf is None or inf['lam'] != 1 or inf['est_cat'] >= CAP:
                continue
            exs_all.append(inf['extras'])
            keep.append(i)
        idx = np.array(keep, dtype=np.int64)
        assert np.array_equal(idx, z['r_idx']), 'recovered set differs'
        gseed = seed * 7 + 3
        lgX = M.lgX_rec()
    if limit:
        idx = idx[:limit]
        if exs_all is not None:
            exs_all = exs_all[:limit]
    S = len(idx)
    Dk = D[idx]
    fx, fz = r['fx'][idx], r['fz'][idx]
    fin_keep = None
    del r
    # reference pass-alone gaps (ideal final round) of these shots: t60t npz (production set) or C's npz (recovered)
    import glob as _glob
    if not rec:
        t6 = np.load(sorted(_glob.glob(tag + '.jsonl.q*.npz'))[0])
        g0 = {'X': t6['gX'][:len(idx)], 'Z': t6['gZ'][:len(idx)]}
    else:
        g0 = {'X': cz['gX'][:len(idx)], 'Z': cz['gZ'][:len(idx)]}
    res = {k: [] for k in ('nIX', 'nIZ', 'nuX', 'nuZ', 'gZj', 'obsZ', 'gpuX', 'gpuZ', 'difX', 'difZ')}
    chk = {'X': [0, 0], 'Z': [0, 0]}
    pre = ('r_' if rec else ('p_' if 'p_gZ' in z.files else ''))
    ref_obs = z[pre + 'obsZ'][:S]
    if mode == 'A':
        layout = None
    elif mode == 'R':
        layout = detect_layout(M.Gs, M.sc, fx, fz, gseed, ref_obs)
        assert layout != 'none', 'no sampling layout reproduces the reference observables'
    else:
        layout = int(mode)
    print('sampling layout', layout, flush=True)
    for b, (s0, s1, stim_seed) in enumerate(units(S, gseed, layout)):
        sl = slice(s0, s1)
        Db = Dk[sl]
        mZl, mXl = M.oi.m_last(Db, fx[sl], fz[sl])
        det, obs = sample_block(M.Gs, M.sc, fx[sl], fz[sl], stim_seed)
        I = sample.apply_refs(M.G, det, mZl, mXl)
        res['obsZ'].append(obs[:, 1])
        if M.JZ is not None and b == 0:
            import zsplit_t
            sz = M.JZ.syndromes('Z', Db, I)
            _, gZj, _ = zsplit_t.decode_gap_w(M.JZ.m['Z'], sz)
            res['gZj'].append(gZj)
        for s in 'XZ':
            u, iv = M.handover(s, Db, I)
            res['nI' + s].append(iv.sum(axis=1).astype(np.int16))
            res['nu' + s].append(u.sum(axis=1).astype(np.int16))
            IM = M.IM[s]
            lg = lgX if s == 'X' else M.lg['Z']
            m = A.m[s] if not (rec and s == 'X') else M.A2.m['X']
            fv = (iv ^ u) if variant == 'u' else (iv.copy() if variant == 'I' else np.zeros_like(iv))
            msyn = m.syndromes(Db)
            dif = np.any(msyn[:, IM.final_cols] != fv, axis=1)       # u-row differs from the ideal-round row
            gp = g0[s][sl].astype(float).copy()
            sel = np.flatnonzero(dif)
            if b == 0:
                sel_eval = np.arange(Db.shape[0])                      # check block: evaluate every shot
            else:
                sel_eval = sel
            if len(sel_eval):
                if s == 'Z':
                    if exs_all is None:
                        ex = [TE.extras(Db[i]) for i in sel_eval]
                    else:
                        ex = [exs_all[s0 + i] for i in sel_eval]
                else:
                    ex = None
                Wv, ov = pass_weights(lg, m, IM, Db[sel_eval], fv[sel_eval], ex)
                gv = gap_db(Wv, ov)
                if b == 0:
                    same = ~dif[sel_eval]
                    chk[s][0] += int(same.sum())
                    chk[s][1] += int((np.abs(np.minimum(gv[same], 998) - np.minimum(gp[sel_eval][same], 998)) > 1e-3).sum())
                gp[sel_eval] = gv
            res['gpu' + s].append(gp)
            res['dif' + s].append(dif)
        print('block %d (%d shots) %.0fs' % (b, Db.shape[0], time.time() - t0), flush=True)
    print('shortcut check (first block, u-row = ideal-round row): X %d shots, %d gap mismatches; Z %d shots, %d mismatches'
          % (chk['X'][0], chk['X'][1], chk['Z'][0], chk['Z'][1]), flush=True)
    W = {}
    outd = dict(idx=idx.astype(np.int32), seed=np.int64(seed), rec=np.int64(rec))
    for k, v in list(res.items()) + list(W.items()):
        if v:
            outd[k] = np.concatenate(v)
    np.savez_compressed(out + '.tmp.npz', **outd)
    os.replace(out + '.tmp.npz', out)
    # checks against the reference
    n = S
    if M.JZ is not None and (pre + 'gZ') in z.files:
        nj = len(outd['gZj'])
        dz = np.abs(np.minimum(outd['gZj'], 998) - np.minimum(z[pre + 'gZ'][:nj], 998))
        print('joint Z gap reproduced (first block): max diff %.3g, %d of %d differ > 1e-6' % (dz.max(), (dz > 1e-6).sum(), nj))
    if (pre + 'obsZ') in z.files:
        print('obsZ equal: %d of %d' % ((outd['obsZ'] == z[pre + 'obsZ'][:n]).sum(), n))
    print('total %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('tag')
    ap.add_argument('pir')
    ap.add_argument('q')
    ap.add_argument('noise')
    ap.add_argument('mode')
    ap.add_argument('ref')
    ap.add_argument('out')
    ap.add_argument('--rec', action='store_true')
    ap.add_argument('--limit', type=int, default=0)
    ap.add_argument('--work', default=None)
    ap.add_argument('--variant', default='u')
    a = ap.parse_args()
    run(a.tag, a.pir, a.q, a.noise, a.mode, a.ref, a.out, rec=a.rec, limit=a.limit, work=a.work, variant=a.variant)
