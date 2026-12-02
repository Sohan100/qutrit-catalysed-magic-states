"""R10A2 copy (env STACK_GROWTH_KW adds GrowthV options, e.g. {\"pre_rounds\": 1}) of the R7D copy (candidate.py from R7D_design/code/c7) of the R4V copy of R2I_compact/code/stage_impl.py: identical except that the growth stage takes p=<value> (default 0.001).
R2I_compact (decoder study round 2, agent I): per-chunk stages of the combined pipeline for set 3b compact.

  pass   <tag> <pir> <q> <design> <noise>
         C's probabilistic catalyst acceptance v3 (C_catrule/code/candidate.py, unchanged, lambda prior 2e-2,
         cap 1e-2) -> <tag>.r2iC.npz, and the pass volume bookkeeping -> <tag>.r2iV.json.
  growth <tag> <pir> <q> <design> <noise> [rec]
         growth into the 15x15 code (c25/growth3 models, A's g3cand logic without JHyb and soft sums) for the
         production-accepted shots (skipped with 'rec') and for the C-recovered shots -> <tag>.r2iG.npz.
         Production growth decoder: X split decoder (XSW, weights WX), Z joint matching (WpZ).  A's ZT: Z split
         decoder with catalyst extras (production transients for production shots, C's posterior extras for
         recovered shots), weights WtZ.  ZM = per-class min(WpZ, WtZ) is formed in the analysis.
         Recovered shots: own growth seed (seed*7+3), X sector with C's lambda prior (analyzer lam_soft = 2e-2).
Every model is built from the PIR passed in (mirrors, catalyst series, transients, persistent table, joint model),
so E's B circuits (RTDEC lines) get their own.
"""
import contextlib
import glob
import json
import os
import re
import runpy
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
G3SRC = _first('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src')
CCODE = _first('@QCAT_ROOT@/data/C_catrule/code', '@QCAT_ROOT@/data/C_catrule/code')
# R7D: candidate.py comes from R7D's c7 copy (soft catalyst preparation), catpost and the rest from C_catrule
CCODE0 = CCODE
CCODE = _first('@QCAT_ROOT@/data/R7D_design/code/c7', '@QCAT_ROOT@/data/R7D_design/code/c7')
ACODE = _first('@QCAT_ROOT@/data/A_growth3/code', '@QCAT_ROOT@/data/A_growth3/code')
QREC = 2e-2
CAP = 1e-2
# R7D: size of the grown rotated code (env STACK_GROWTH_D, default 15)
GROW_D = int(os.environ.get('STACK_GROWTH_D', '15'))
for _p in (PROTO, G3SRC, ACODE, CCODE0):
    if _p and _p not in sys.path:
        sys.path.insert(0, _p)


def shots_file(tag):
    if os.path.exists(tag + '.jsonl'):
        return tag + '.jsonl'
    return tag + '.jsonl.gz'


def n_total_of(tag):
    return int(json.load(open(tag + '.engine.json'))['agg']['shots'])


def seed_of(tag):
    return int(re.search(r'\.s(\d+)$', tag).group(1))


# ---------------------------------------------------------------------------------------------------- pass stage
def run_pass(tag, pir, q, limit=0, outp=None):
    outp = outp or tag
    out = outp + '.r2iC.npz'
    try:
        valid = 'idx_ok' in np.load(out).files
    except Exception:
        valid = False
    if not valid:
        # write outside the output folder first, then copy the bytes in (a killed run leaves no partial npz)
        import tempfile
        tmpd = tempfile.mkdtemp()
        tmp_out = os.path.join(tmpd, 'c.npz')
        argv = [os.path.join(CCODE, 'candidate.py'), pir, shots_file(tag), str(n_total_of(tag)), str(q), tmp_out,
                str(QREC), str(CAP)]
        if limit:
            argv.append(str(limit))
        old = sys.argv
        sys.argv = argv
        try:
            with open(outp + '.r2iC.log', 'w') as fh, contextlib.redirect_stdout(fh):
                runpy.run_path(argv[0], run_name='__main__')
        finally:
            sys.argv = old
        with open(tmp_out, 'rb') as fi, open(out, 'wb') as fo:
            fo.write(fi.read())
    if not os.path.exists(outp + '.r2iV.json') and os.environ.get('R2I_NOVOL') != '1':
        vol(tag, pir, outp)


def vol(tag, pir, outp=None):
    """Pass volume (qudit-rounds) as E_protocol/code/vol.py: live qudits per compiled tick, an engine-aborted attempt
    stops at its abort tick; a completed attempt stops at its TL2 rejection tick (production, rule applied in real
    time) or runs to the end (C's rule needs the whole catalyst history: no early stop).  Also the qubit part of the
    CPREP-aborted attempts (not spent when a failed catalyst preparation restarts alone)."""
    from shots import load_rows
    from post.softcat import CatalystSeries
    meta = json.load(open(pir[:-4] + '.meta.json'))
    TPR = {'SI1000': 11.0, 'SD6': 6.0}[meta['noise']['name']]
    proto = meta['meta']['protocol']
    lc = np.array(meta['live_counts'])
    live = lc.sum(axis=1)
    liveq = lc[:, 0]
    tick_orig = np.array(meta['tick_orig'])
    det_tick = np.array(meta['det_tick'])
    ideal = [ph for ph in proto.get('phases', []) if ph['name'] == 'ideal_final_round']
    c_end = int(np.searchsorted(tick_orig, ideal[0]['t0']))
    cum = np.concatenate([[0], np.cumsum(live)])
    cumq = np.concatenate([[0], np.cumsum(liveq)])
    tags = meta['det_tags']
    cprep_t = {int(det_tick[i]) for i, g in enumerate(tags) if 'PS' in g and 'CPREP' in g}
    eng = json.load(open(tag + '.engine.json'))['agg']
    n_total = eng['shots']
    V_ab = V_cpq = 0.0
    n_ab = n_cp = 0
    for a, cnt in eng['abort_hist'].items():
        c = min(int(a) + 1, c_end)
        V_ab += cnt * cum[c]
        n_ab += cnt
        if int(a) in cprep_t:
            V_cpq += cnt * cumq[c]
            n_cp += cnt
    cser = CatalystSeries(pir)
    nout = len(json.load(open(pir[:-4] + '.outer.json'))['data_ids'])
    r = load_rows(shots_file(tag), len(tags), nout)
    D = r['D']
    t_rej = np.full(D.shape[0], c_end, dtype=np.int64)
    for key, ds in cser.series.items():
        if len(ds) < 2:
            continue
        cs = np.cumsum(D[:, ds], axis=1)
        hit = cs >= 2
        anyh = hit.any(axis=1)
        first = np.argmax(hit, axis=1)
        tt = det_tick[np.array(ds)][first]
        t_rej = np.where(anyh, np.minimum(t_rej, tt + 1), t_rej)
    V_tl2 = float(cum[np.minimum(t_rej, c_end)].sum())
    V_full = float(cum[c_end]) * D.shape[0]
    res = dict(n_total=int(n_total), n_rows=int(D.shape[0]), n_ab=int(n_ab), n_cprep=int(n_cp), tpr=TPR,
               V_ab=V_ab / TPR, V_cprep_qubit=V_cpq / TPR, V_rows_tl2=V_tl2 / TPR, V_rows_full=V_full / TPR,
               V_attempt_full=float(cum[c_end]) / TPR)
    json.dump(res, open((outp or tag) + '.r2iV.json', 'w'))
    return res


# -------------------------------------------------------------------------------------------------- growth stage
def batched(fn, n, *arrays, block=None, **kw):
    """g3cand.batched: call fn on row blocks (memory cap) and concatenate (tuples of arrays or dicts of arrays)."""
    block = block or int(os.environ.get('G3BLOCK', '6000'))
    outs = []
    for s0 in range(0, n, block):
        sl = slice(s0, min(n, s0 + block))
        args = [a[sl] for a in arrays]
        kw2 = {k: (v[sl] if isinstance(v, list) else v) for k, v in kw.items()}
        outs.append(fn(*args, **kw2))
    if not outs:
        return fn(*arrays, **kw)
    res = []
    for j in range(len(outs[0])):
        if isinstance(outs[0][j], dict):
            res.append({k: np.concatenate([o[j][k] for o in outs]) for k in outs[0][j]})
        else:
            res.append(np.concatenate([o[j] for o in outs]))
    return tuple(res)


class GrowthModels:
    def __init__(self, pir, q, noise, p, work, need_rec=True):
        import common as C
        d = os.path.join(work, 'p%d' % os.getpid())
        os.makedirs(d, exist_ok=True)
        C.G3 = d
        C.TMP = os.path.join(d, 'tmp')
        self.C = C
        import growth
        import interface
        import joint
        import passdec
        import g3run
        if os.environ.get('STACK_FLIP1') in ('1', 'x'):
            import zsplit10 as zsplit_t   # R10A2: hand-over enumeration with every single flip (x: X sector only)
        else:
            import zsplit_t
        from post.mirror import make_gap_matching
        from post.liftgap import LiftGap2
        self.pir, self.q = pir, float(q)
        self.oi = C.OuterInfo(pir)
        var = os.environ.get('STACK_GROWTH', 'base')
        if var == 'base':
            self.G = growth.Growth(self.oi.R, self.oi.C, GROW_D, 5, noise, float(p))
            # single-fault test (R2I_ZERO_NOISE=1): the growth is sampled without noise, the decoders keep the noisy model
            self.Gs = (growth.Growth(self.oi.R, self.oi.C, GROW_D, 5, noise, float(p), zero_noise=True)
                       if os.environ.get('R2I_ZERO_NOISE') == '1' else self.G)
        else:
            # R4V: R2L's growth placements (growthv.GrowthV, same interface as growth.Growth), e.g. off2d = the 7x7
            # patch two rows and two columns in from the corner with the new corner blocks split on their diagonal
            r2l = _first('@QCAT_ROOT@/data/R2L_growth/code', '@QCAT_ROOT@/data/R2L_growth/code',
                         os.path.expanduser('~/mnt/qcat/data/R2L_growth/code'))
            if r2l not in sys.path:
                sys.path.insert(0, r2l)
            import growthv
            kw = {'off2d': dict(place='off2', init='diag'), 'off2': dict(place='off2')}[var]
            kw.update(json.loads(os.environ.get('STACK_GROWTH_KW', '{}') or '{}'))   # R10A2: extra GrowthV options (pre_rounds)
            self.G = growthv.GrowthV(self.oi.R, self.oi.C, GROW_D, 5, noise, float(p), **kw)
            self.Gs = (growthv.GrowthV(self.oi.R, self.oi.C, GROW_D, 5, noise, float(p), zero_noise=True, **kw)
                       if os.environ.get('R2I_ZERO_NOISE') == '1' else self.G)
            print('growth placement', var, kw, flush=True)
        self.A = passdec.make_analyzer(pir, self.q)
        self.IM = {s: interface.InterfaceMatcher(s, self.A.m[s], self.G, self.oi) for s in 'XZ'}
        self.GD = {}
        for s in 'XZ':
            circ, sel = self.G.standalone_circuit(s)
            self.GD[s] = (g3run._gapm(circ), np.array(sel, dtype=np.int64))
        self.JZ = joint.JointModel(pir, self.G, self.q, oi=self.oi, growth=True, sectors='Z')
        nb = make_gap_matching(self.JZ.m['Z'], self.JZ.m['Z'].flag_cols)
        assert nb == 0, nb
        mZ = self.A.m['Z']
        self.lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
        mg, sel = self.GD['Z']
        self.ZS = zsplit_t.ZSplitT(self.A, self.IM['Z'], mg, sel, self.oi, self.lgZ, None, soft=False)
        mgx, selx = self.GD['X']
        self.XSW = zsplit_t.ZSplitT(self.A, self.IM['X'], mgx, selx, self.oi, self.A.m['X'].ilp, None, soft=False,
                                    sector='X')
        self.XSW2 = None
        if os.environ.get('STACK_FLIP1') in ('1', 'x'):
            self.XSW.flip1 = True
            self.ZS.flip1 = os.environ.get('STACK_FLIP1') == '1'
        self._need_rec = need_rec

    def xsw2(self):
        # recovered shots: X sector with C's lambda prior (candidate.py decodes them with lam_soft = QREC); built
        # only when needed (memory)
        if self.XSW2 is None:
            import passdec
            if os.environ.get('STACK_FLIP1') in ('1', 'x'):
                import zsplit10 as zsplit_t
            else:
                import zsplit_t
            mgx, selx = self.GD['X']
            self.A2 = passdec.make_analyzer(self.pir, QREC)
            self.XSW2 = zsplit_t.ZSplitT(self.A2, self.IM['X'], mgx, selx, self.oi, self.A2.m['X'].ilp, None,
                                         soft=False, sector='X')
            if os.environ.get('STACK_FLIP1') in ('1', 'x'):
                self.XSW2.flip1 = True
        return self.XSW2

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

    def grow(self, D, fx, fz, psi, gseed, exs, xsw, ckpt=None):
        B = int(os.environ.get('R2I_GBLOCK', '4096'))
        S = D.shape[0]
        if S <= B and ckpt is None:
            return self._grow(D, fx, fz, psi, gseed, exs, xsw)
        outs, tms = [], {}
        for b, s0 in enumerate(range(0, S, B)):
            sl = slice(s0, min(S, s0 + B))
            cf = (ckpt + '.b%d.npz' % b) if ckpt else None
            o = None
            if cf and os.path.exists(cf):
                try:
                    z = np.load(cf)
                    o = {k: z[k] for k in z.files}
                    if len(o['F']) != sl.stop - sl.start:
                        o = None
                except Exception:
                    o = None
            if o is None:
                o, t_ = self._grow(D[sl], fx[sl], fz[sl], psi[sl], gseed + 1000 * b, exs[sl], xsw)
                if cf:
                    np.savez(cf + '.tmp.npz', **o)
                    os.replace(cf + '.tmp.npz', cf)
            else:
                t_ = {}
            outs.append(o)
            for k, v in t_.items():
                tms[k] = tms.get(k, 0.0) + v
        out = {}
        for k in outs[0]:
            out[k] = np.concatenate([o[k] for o in outs]) if np.ndim(outs[0][k]) else outs[0][k]
        return out, tms

    def _grow(self, D, fx, fz, psi, gseed, exs, xsw):
        import sample
        import zsplit_t
        from post.decoders import fidelity
        S = D.shape[0]
        tm = {}
        t1 = time.time()
        mZl, mXl = self.oi.m_last(D, fx, fz)
        det, obs = sample.sample_growth(self.Gs, fx, fz, gseed)
        I = sample.apply_refs(self.G, det, mZl, mXl)
        tm['sim'] = time.time() - t1
        t1 = time.time()
        sz = self.JZ.syndromes('Z', D, I)
        pZ, gZ, WpZ = batched(lambda s_: zsplit_t.decode_gap_w(self.JZ.m['Z'], s_), S, sz)
        tm['z_prod'] = time.time() - t1
        t1 = time.time()
        uX, _ = self.handover('X', D, I)
        pX, gX, xinfo = batched(xsw.decode, S, D, I, uX, exs=[[] for _ in range(S)])
        tm['x_prod'] = time.time() - t1
        aX = (obs[:, 0] ^ pX).astype(np.uint8)
        b = (obs[:, 1] ^ pZ).astype(np.uint8)
        F = fidelity(psi, aX, b) if S else np.zeros(0)
        t1 = time.time()
        uZ, _ = self.handover('Z', D, I)
        self.ZS.wcache = {}
        pZt, gZt, zinfo = batched(self.ZS.decode, S, D, I, uZ, exs=exs)
        tm['z_t'] = time.time() - t1
        bt = (obs[:, 1] ^ pZt).astype(np.uint8)
        FZt = fidelity(psi, aX, bt) if S else np.zeros(0)
        out = dict(F=F, gX=gX, gZ=gZ, WpZ=WpZ, WX=xinfo['W'], ovX=xinfo['overflow'], WtZ=zinfo['W'], gZt=gZt,
                   FZt=FZt, ovZ=zinfo['overflow'], has_ex=zinfo['has_ex'], obsX=obs[:, 0].astype(np.uint8),
                   obsZ=obs[:, 1].astype(np.uint8), aX=aX, nfg=det.sum(axis=1).astype(np.int16), seed=np.int64(gseed))
        return out, tm


def run_growth(tag, pir, q, design, noise, rec_only=False, p='0.001', limit=0, work=None, outp=None):
    outp = outp or tag
    out_f = outp + '.r2iG.npz'
    if os.path.exists(out_f):
        return
    t0 = time.time()
    from shots import load_rows
    from catpost import CatPosterior
    from post.liftgap_t import TransientExtras
    work = work or os.path.join(os.path.dirname(outp), 'work')
    cz = np.load(outp + '.r2iC.npz') if os.path.exists(outp + '.r2iC.npz') else (
        np.load(tag + '.r2iC.npz') if os.path.exists(tag + '.r2iC.npz') else None)   # R10A2: C stage of the source chunk
    if rec_only and cz is None:
        raise RuntimeError('recovered-shot growth needs the C stage output ' + outp + '.r2iC.npz')
    rec = cz['idx_rec'] if (cz is not None and 'idx_rec' in cz.files) else np.zeros(0, np.int64)
    M = GrowthModels(pir, q, noise, p, work, need_rec=len(rec) > 0)
    A = M.A
    tm = dict(models=time.time() - t0)
    t1 = time.time()
    r = load_rows(shots_file(tag), A.ndet, len(A.outer['data_ids']))
    D = r['D']
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    psok = ~D[:, ps].any(axis=1)
    lam_raw, syn0 = A.catfinal.decode(r['fin'], correct=False)
    tl2 = A.cser.accept_matrix2(D)
    ok = psok & tl2 & syn0 & (lam_raw == 1)
    tm['load'] = time.time() - t1
    seed = seed_of(tag)
    res = dict(n_total=np.int64(n_total_of(tag)), n_rows=np.int64(D.shape[0]))
    # production set (as t60t / g3cand: the policy's acceptance, transients fitted on its shots)
    idx = np.flatnonzero(ok)
    if limit:
        idx = idx[:limit]
    # R11Y: growth only for a subset of rows (env R11Y_SUBSET = json with a list 'added' of {'pos': row position})
    sub = None
    if os.environ.get('R11Y_SUBSET'):
        sub = np.array(sorted(a['pos'] for a in json.load(open(os.environ['R11Y_SUBSET']))['added']), dtype=np.int64)
        idx = idx[np.isin(idx, sub)]
        rec = rec[np.isin(rec, sub)]
        print('R11Y subset: %d production rows, %d recovered rows' % (len(idx), len(rec)), flush=True)
    npz = sorted(glob.glob(tag + '.jsonl.q*.npz'))
    if npz:
        z = np.load(npz[0])
        assert len(z['F']) == ok.sum(), ('t60t npz length', len(z['F']), int(ok.sum()))
    TE = TransientExtras(pir, M.lgZ, A.m['Z'], M.q, kappa=0.2, scale=1.0)
    TE.fit(D[ok])
    M.ZS.TE = TE
    if not rec_only and len(idx):
        exs = [TE.extras(D[i]) for i in idx]
        o, t_ = M.grow(D[idx], r['fx'][idx], r['fz'][idx], r['psi'][idx], seed * 7 + 1, exs, M.XSW,
                       ckpt=(outp + '.ckp') if os.environ.get('R2I_CKPT', '1') == '1' else None)
        res.update({'p_' + k: v for k, v in o.items()})
        res['p_idx'] = idx.astype(np.int32)
        tm.update({'p_' + k: v for k, v in t_.items()})
        print('production set: %d shots, failures prod %d ZT %d (%.0fs)' % (
            len(idx), int((1 - o['F'] > 1e-6).sum()), int((1 - o['FZt'] > 1e-6).sum()), time.time() - t0), flush=True)
    # C-recovered set: C's posterior extras for the Z split decoder, C's lambda prior in X
    if len(rec):
        if limit:
            rec = rec[:limit]
        t1 = time.time()
        CP = CatPosterior(pir, M.lgZ, A.m['Z'], M.q, catfinal=A.catfinal, kappa_m=0.5, max_missing=2, max_resid=int(os.environ.get('MAX_RESID', '0')))   # R11Y: env MAX_RESID
        CP.fit(D[ok])
        exs = []
        keep = []
        for i in rec:
            inf = CP.explain2(D[i], r['fin'][i], bool(syn0[i]), int(lam_raw[i]))
            if inf is None or inf['lam'] != 1 or inf['est_cat'] >= CAP:
                continue
            exs.append(inf['extras'])
            keep.append(i)
        keep = np.array(keep, dtype=np.int64)
        assert len(keep) == len(rec), ('recovered set not reproduced', len(keep), len(rec))
        tm['rec_extras'] = time.time() - t1
        o, t_ = M.grow(D[keep], r['fx'][keep], r['fz'][keep], r['psi'][keep], seed * 7 + 3, exs, M.xsw2(),
                       ckpt=(outp + '.ckr') if os.environ.get('R2I_CKPT', '1') == '1' else None)
        res.update({'r_' + k: v for k, v in o.items()})
        res['r_idx'] = keep.astype(np.int32)
        tm.update({'r_' + k: v for k, v in t_.items()})
        print('recovered set: %d shots, failures prod %d ZT %d' % (
            len(keep), int((1 - o['F'] > 1e-6).sum()), int((1 - o['FZt'] > 1e-6).sum())), flush=True)
    tm['total'] = time.time() - t0
    res['timing'] = json.dumps({k: round(v, 1) for k, v in tm.items()})
    np.savez_compressed(out_f, **res)
    print(json.dumps({k: round(v, 1) for k, v in tm.items()}), flush=True)


def main(argv):
    stage, tag, pir, q, design, noise = argv[:6]
    outp = None
    if '::' in tag:
        tag, outp = tag.split('::')
        os.makedirs(os.path.dirname(outp), exist_ok=True)
    extra = argv[6:]
    limit = int(os.environ.get('R2I_LIMIT', '0'))
    if stage == 'pass':
        run_pass(tag, pir, q, limit=limit, outp=outp)
    elif stage == 'growth':
        with open((outp or tag) + '.r2iG.log', 'a') as fh, contextlib.redirect_stdout(fh):
            pv = [x[2:] for x in extra if x.startswith('p=')]
            run_growth(tag, pir, q, design, noise, rec_only=('rec' in extra), p=(pv[0] if pv else '0.001'), limit=limit, outp=outp)
    else:
        raise ValueError(stage)


if __name__ == '__main__':
    main(sys.argv[1:])
