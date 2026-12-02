"""R5G_set3a: growth of set 3a (9x7 surface code + Golay [[11,1,5]]_3 Steane catalyst) into the 15x15 code with the
adopted pass: production shots (t60b, qudit rule) and the shots that R2J's Steane catalyst posterior v4 recovers (CAND,
cand3.py), so that CAND and P5X arms can enter growth.

Port of R2M's g3m.py (deep set 3b) and R2I's stage_impl.py growth stage to the Steane-catalyst pipeline:
  - production set: the production-accepted shots of the chunk, growth seed = seed*7 + 1 (as c25/growth3/src/g3run.py,
    so the production growth decision of the same run is the production reference), X split decoder XSW (the
    production X split), Z joint matching (weights WpZ, the production decision) and A's ZT split decoder (weights WtZ,
    no catalyst extras: t60b has no transients); ZM = per-class min(WpZ, WtZ) in the analysis.
  - recovered set: the CAND-recovered shots (idx_rec of <tag>.cand.npz), own growth seed seed*7 + 5, X sector XSW, and
    for P5X also XSW on R3P's no-window X model (XW: rejw=None, the pessimistic gap is formed in the analysis), Z joint
    matching and ZT with the Steane posterior's dephasing extras (steanepost2.SteanePost.extras, with the chunk's mu
    from the cand npz, est_cat checked against the cand npz).
F is exact (post/decoders.fidelity from the engine's psi, the final frame and the growth sample).

    python g3a.py chunk <tag> <pir> <q> <noise> [--p 0.001] [--place base|off2d] [--no-rec] [--no-xw] [--out <file>]
    python g3a.py census <dump.jsonl.gz> <pir> <q> <noise> <mu.json> <out.json> [--cap 0.05] [--place ...]
    python g3a.py gcensus <pir> <q> <noise> <out.json> [--place ...]
tag = <dir>/<design>.<noise>.<p>.s<seed> with <tag>.engine.json, <tag>.jsonl(.gz), <tag>.cand.npz.
"""
import argparse
import gzip
import json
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


HOME = os.path.expanduser('~')
HERE = os.path.dirname(os.path.abspath(__file__))
PROTO = _first('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim',
               HOME + '/mnt/qcat/root/home/claude/work/protosim')
G3SRC = _first('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src',
               HOME + '/mnt/qcat/root/tmp/claude-0/scratch/c25/growth3/src')
ACODE = _first('@QCAT_ROOT@/data/A_growth3/code', '@QCAT_ROOT@/data/A_growth3/code', HOME + '/mnt/qcat/data/A_growth3/code')
R2J = _first('@QCAT_ROOT@/data/R2J_steane/code', '@QCAT_ROOT@/data/R2J_steane/code', HOME + '/mnt/qcat/data/R2J_steane/code')
R2L = _first('@QCAT_ROOT@/data/R2L_growth/code', '@QCAT_ROOT@/data/R2L_growth/code', HOME + '/mnt/qcat/data/R2L_growth/code')
for _p in (PROTO, G3SRC, ACODE, R2J, HERE):
    if _p and _p in sys.path:
        sys.path.remove(_p)
    if _p:
        sys.path.insert(0, _p)

INF = 1e300
LN10 = np.log(10.0)
GBLOCK = int(os.environ.get('G3BLOCK', '4000'))


def batched(fn, n, *arrays, block=None, **kw):
    """Call fn on row blocks of the arrays (memory cap) and concatenate (tuples of arrays or dicts of arrays)."""
    block = block or GBLOCK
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


class Models:
    """Growth models of one design point (built from the PIR passed in, so rx circuits get their own)."""

    def __init__(self, pir, q, noise, p, work, place='base', zero_noise=False, xw=True):
        import common as C
        d = os.path.join(work, 'p%d' % os.getpid())
        os.makedirs(d, exist_ok=True)
        C.G3 = d
        C.TMP = os.path.join(d, 'tmp')
        self.C = C
        import g3run
        import growth
        import interface
        import joint
        import passdec
        import zsplit_t
        from post.liftgap import LiftGap2
        from post.mirror import make_gap_matching
        from post.soft import SoftAnalyzer
        t0 = time.time()
        self.pir, self.q, self.noise, self.p, self.place = pir, float(q), noise, float(p), place
        self.oi = C.OuterInfo(pir)
        R0, C0 = self.oi.R, self.oi.C
        if place == 'base':
            self.G = growth.Growth(R0, C0, 15, 5, noise, float(p))
            self.Gs = growth.Growth(R0, C0, 15, 5, noise, float(p), zero_noise=True) if zero_noise else self.G
        else:
            if R2L not in sys.path:
                sys.path.insert(0, R2L)
            import growthv
            kw = {'off2d': dict(place='off2', init='diag'), 'off2': dict(place='off2')}[place]
            self.G = growthv.GrowthV(R0, C0, 15, 5, noise, float(p), **kw)
            self.Gs = growthv.GrowthV(R0, C0, 15, 5, noise, float(p), zero_noise=True, **kw) if zero_noise else self.G
        self.A = passdec.make_analyzer(pir, self.q)
        assert self.A.qrule is not None, 'not a Steane-catalyst PIR (no qudit rule)'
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
        self.B = self.IMB = self.XSWB = None
        if xw:
            # R3P's XW: the X mirror without the rejection windows (column X errors inside a CC window allowed)
            self.B = SoftAnalyzer(pir, policy='tl2s', rejw=None, xdec='lift2', tref='g1', lam_soft=self.q, rej_mode='mark')
            self.IMB = interface.InterfaceMatcher('X', self.B.m['X'], self.G, self.oi)
            self.XSWB = zsplit_t.ZSplitT(self.B, self.IMB, mgx, selx, self.oi, self.B.m['X'].ilp, None, soft=False,
                                         sector='X')
        self.SP = None
        self.t_models = time.time() - t0

    def steane(self, mu):
        """R2J's Steane catalyst posterior v4 on this analyzer's Z LiftGap2 (the extras refer to its nodes)."""
        if self.SP is None:
            from steanepost2 import SteanePost
            self.SP = SteanePost(self.pir, self.lgZ, self.A.m['Z'], self.q)
        self.SP.set_mu({s: np.asarray(mu[s], float) for s in 'XZ'})
        return self.SP

    @staticmethod
    def _handover(IM, m, D, I):
        msyn = m.syndromes(D)
        if m.flag_cols:
            msyn[:, m.flag_cols] = 0
        gsyn = I[:, IM.sel].copy()
        iv = gsyn[:, IM.g_cols].copy()
        msyn[:, IM.final_cols] = iv
        gsyn[:, IM.g_cols] = 0
        return IM.infer(msyn, gsyn), iv

    def grow(self, D, fx, fz, psi, gseed, exs, xw=False, want_x=True):
        """Growth of S pass shots (one stim sampling call with seed gseed, as g3run) and every decoder."""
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
        tm['z_joint'] = time.time() - t1
        out = dict(nfg=det.sum(axis=1).astype(np.int16), obsX=obs[:, 0].astype(np.uint8), obsZ=obs[:, 1].astype(np.uint8),
                   gZ=gZ, WpZ=WpZ, pZ=pZ.astype(np.uint8))
        t1 = time.time()
        if want_x:
            uX, _ = self._handover(self.IM['X'], self.A.m['X'], D, I)
            pX, gX, xinfo = batched(self.XSW.decode, S, D, I, uX, exs=[[] for _ in range(S)])
            out.update(pX=pX.astype(np.uint8), gX=gX, WX=xinfo['W'], ovX=xinfo['overflow'], nvarX=xinfo['nvar'].astype(np.int16))
        else:
            pX = np.zeros(S, np.uint8)
        tm['x'] = time.time() - t1
        aX = (obs[:, 0] ^ pX).astype(np.uint8)
        b = (obs[:, 1] ^ pZ).astype(np.uint8)
        out['F'] = fidelity(psi, aX, b) if S else np.zeros(0)
        t1 = time.time()
        uZ, _ = self._handover(self.IM['Z'], self.A.m['Z'], D, I)
        self.ZS.wcache = {}
        pZt, gZt, zinfo = batched(self.ZS.decode, S, D, I, uZ, exs=exs)
        tm['z_t'] = time.time() - t1
        bt = (obs[:, 1] ^ pZt).astype(np.uint8)
        out.update(pZt=pZt.astype(np.uint8), gZt=gZt, WtZ=zinfo['W'], ovZ=zinfo['overflow'], has_ex=zinfo['has_ex'],
                   FZt=fidelity(psi, aX, bt) if S else np.zeros(0))
        if xw and self.XSWB is not None:
            t1 = time.time()
            uXB, _ = self._handover(self.IMB, self.B.m['X'], D, I)
            pXB, gXB, xbinfo = batched(self.XSWB.decode, S, D, I, uXB, exs=[[] for _ in range(S)])
            out.update(pXB=pXB.astype(np.uint8), gXB=gXB, WXB=xbinfo['W'], ovXB=xbinfo['overflow'])
            tm['xw'] = time.time() - t1
        return out, tm


# ------------------------------------------------------------------------------------------------- shots
def open_any(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt')
    if not os.path.exists(path) and os.path.exists(path + '.gz'):
        return gzip.open(path + '.gz', 'rt')
    return open(path)


def load_rows(path, ndet, nout, dump=False):
    """Completed engine rows (as SoftAnalyzer.load keeps them): D, fx, fz, psi, fin (+ fault metadata for dumps)."""
    dets, fxs, fzs, psis, fins, metas = [], [], [], [], [], []
    with open_any(path) as fh:
        for l in fh:
            l = l.strip()
            if not l:
                continue
            try:
                d = json.loads(l)
            except json.JSONDecodeError:
                d = json.loads(l + '}')           # the engine's single-fault dump drops the last brace
            s = d.get('shot', d)
            if s.get('st') not in ('accepted', 'completed') or 'fin' not in s:
                continue
            dets.append(np.asarray(s.get('det', []), dtype=np.int32))
            fxs.append(s['fx'] if isinstance(s['fx'], str) else ''.join(str(int(x)) for x in s['fx']))
            fzs.append(s['fz'] if isinstance(s['fz'], str) else ''.join(str(int(x)) for x in s['fz']))
            p = s['psi']
            psis.append((p[0] + 1j * p[1], p[2] + 1j * p[3]))
            fins.append(s['fin'])
            if dump:
                metas.append((d.get('loc'), d.get('k'), d.get('op'), d.get('tick')))
    S = len(dets)
    D = np.zeros((S, ndet), dtype=np.uint8)
    for i, x in enumerate(dets):
        if len(x):
            D[i, x] = 1
    del dets
    fx = (np.frombuffer(''.join(fxs).encode(), dtype=np.uint8).reshape(S, nout) - 48) if S else np.zeros((0, nout), np.uint8)
    fz = (np.frombuffer(''.join(fzs).encode(), dtype=np.uint8).reshape(S, nout) - 48) if S else np.zeros((0, nout), np.uint8)
    return dict(D=D, fx=fx.astype(np.uint8), fz=fz.astype(np.uint8), psi=np.array(psis, dtype=complex).reshape(S, 2),
                fin=fins, meta=metas)


def accept_sets(A, D, fin):
    """production acceptance (t60b / cand3: PS detectors quiet, qudit rule, lambda = 1) and the rule-rejected set"""
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    psok = ~D[:, ps].any(axis=1)
    catok, Mfin = A.qrule.accept(D, fin)
    lam = A.qrule.lam(Mfin)
    ok = psok & catok & (lam == 1)
    return ok, psok & ~catok


def shots_file(tag):
    return tag + '.jsonl' if os.path.exists(tag + '.jsonl') else tag + '.jsonl.gz'


def seed_of(tag):
    return int(re.search(r'\.s(\d+)$', tag).group(1))


# ------------------------------------------------------------------------------------------------- chunk mode
def run_chunk(a):
    tag, pir = a.tag, a.pir
    out_f = a.out or (tag + ('.g3a.npz' if a.place == 'base' else '.g3a_%s.npz' % a.place))
    if a.only == 'rec':
        a.no_prod = True
    elif a.only == 'prod':
        a.no_rec = True
    if os.path.exists(out_f) and not a.force:
        print('exists', out_f)
        return
    t0 = time.time()
    work = a.work or os.path.join(os.path.dirname(os.path.abspath(out_f)), 'gwork')
    M = Models(pir, a.q, a.noise, a.p, work, place=a.place, xw=not a.no_xw)
    A = M.A
    tm = dict(models=round(time.time() - t0, 1))
    print('models %.0fs' % (time.time() - t0), flush=True)
    t1 = time.time()
    r = load_rows(shots_file(tag), A.ndet, len(A.outer['data_ids']))
    D = r['D']
    ok, rej = accept_sets(A, D, r['fin'])
    tm['load'] = round(time.time() - t1, 1)
    c = np.load(a.cand or (tag + '.cand.npz')) if (os.path.exists(a.cand or (tag + '.cand.npz'))) else None
    if c is not None:
        assert int(c['n_rows']) == D.shape[0], ('rows', int(c['n_rows']), D.shape[0])
        assert np.array_equal(np.flatnonzero(ok), c['idx_ok']), 'production set differs from the cand npz'
    elif not a.no_rec:
        raise SystemExit('no cand npz for ' + tag)
    n_total = int(json.load(open(tag + '.engine.json'))['agg']['shots'])
    seed = seed_of(tag)
    res = dict(n_total=np.int64(n_total), n_rows=np.int64(D.shape[0]), place=a.place)
    idx = np.flatnonzero(ok)
    if a.limit:
        idx = idx[:a.limit]
    fl = lambda F_: int((1 - F_ > 1e-6).sum())  # noqa: E731
    if not getattr(a, 'no_prod', False):
        t1 = time.time()
        o, t_ = M.grow(D[idx], r['fx'][idx], r['fz'][idx], r['psi'][idx], seed * 7 + 1, [[] for _ in idx], xw=False)
        res.update({'p_' + k: v for k, v in o.items()})
        res['p_idx'] = idx.astype(np.int32)
        tm.update({'p_' + k: round(v, 1) for k, v in t_.items()})
        print('production set %d: failures prod %d ZT %d (%.0fs)' % (len(idx), fl(o['F']), fl(o['FZt']), time.time() - t1), flush=True)
    rec = c['idx_rec'] if (c is not None and 'idx_rec' in c.files) else np.zeros(0, np.int64)
    rpos = np.arange(len(rec))
    if len(rec) and a.rec_min_db > -1e8:
        # pre-growth filter: grow a recovered shot only when its pass-side key -10 log10(est_cat + 0.75 pwX) (CAND) or
        # -10 log10(est_cat5 + 0.75 pwXW) (P5X, when the rs5 and xw files exist) reaches rec_min_db
        gdb = lambda x: -10 * np.log10(np.maximum(x, 1e-300))  # noqa: E731
        keep = gdb(c['est_cat'] + 0.75 * c['pwX']) >= a.rec_min_db
        if os.path.exists(tag + '.rs5.npz') and os.path.exists(tag + '.xw.npz'):
            r5, x5 = np.load(tag + '.rs5.npz'), np.load(tag + '.xw.npz')
            e5 = r5['est_cat5'] if 'est_cat5' in r5.files else r5['est_cat']
            keep |= gdb(e5 + 0.75 * x5['pwXW']) >= a.rec_min_db
        rpos = np.flatnonzero(keep)
        print('pre-growth filter %.0f dB: %d of %d recovered shots grown' % (a.rec_min_db, len(rpos), len(rec)), flush=True)
    if len(rec) and not a.no_rec:
        if a.limit:
            rpos = rpos[:a.limit]
        rec = rec[rpos]
        t1 = time.time()
        assert rej[rec].all(), 'recovered shots must be rule-rejected'
        SP = M.steane({'X': c['mu_X'], 'Z': c['mu_Z']})
        Cc = SP.SL.codes(D[rec])
        exs, ec = [], np.zeros(len(rec))
        for k in range(len(rec)):
            info, post = SP.explain({'X': Cc['X'][k], 'Z': Cc['Z'][k]})
            ec[k] = info['est_cat']
            exs.append(SP.extras(post))
        ref = c['est_cat'][rpos]
        dif = np.abs(ec - ref)
        assert (dif <= 1e-9 + 1e-6 * np.abs(ref)).all(), ('est_cat not reproduced', float(dif.max()))
        tm['r_extras'] = round(time.time() - t1, 1)
        t1 = time.time()
        o, t_ = M.grow(D[rec], r['fx'][rec], r['fz'][rec], r['psi'][rec], seed * 7 + 5, exs, xw=not a.no_xw)
        res.update({'r_' + k: v for k, v in o.items()})
        res['r_idx'] = rec.astype(np.int32)
        res['r_nex'] = np.array([len(e) for e in exs], dtype=np.int16)
        tm.update({'r_' + k: round(v, 1) for k, v in t_.items()})
        print('recovered set %d: failures prod %d ZT %d (%.0fs)' % (len(rec), fl(o['F']), fl(o['FZt']), time.time() - t1), flush=True)
    tm['total'] = round(time.time() - t0, 1)
    res['timing'] = json.dumps(tm)
    tmp = out_f + '.tmp.npz'
    np.savez_compressed(tmp, **res)
    os.replace(tmp, out_f)
    print(json.dumps(tm), flush=True)


# ------------------------------------------------------------------------------------------------- census mode
def wdec(W):
    W = np.where(np.isfinite(W), W, INF)
    pred = (W[:, 1] < W[:, 0]).astype(np.uint8)
    lo, hi = W.min(axis=1), W.max(axis=1)
    gap = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
    return pred, gap


def run_census(a):
    """Single-fault census of growth with recovered shots: every completed row of an engine single-fault dump (one
    fault per row), production acceptance and CAND recovery as cand3s.py (fixed mu), growth sampled without noise
    (decoders keep the noisy model), unique (D, fx, fz) rows decoded once.  A row is bad when it is accepted (key > 0)
    and F < 1 - 1e-6 under a decoder arm."""
    from post.decoders import fidelity
    sys.path.insert(0, R2J)
    from cand3 import fin_table
    t0 = time.time()
    work = a.work or os.path.join(os.path.dirname(os.path.abspath(a.out)), 'gwork')
    M = Models(a.pir, a.q, a.noise, a.p, work, place=a.place, zero_noise=True, xw=True)
    A = M.A
    r = load_rows(a.dump, A.ndet, len(A.outer['data_ids']), dump=True)
    D = r['D']
    S = D.shape[0]
    ok, rej = accept_sets(A, D, r['fin'])
    mu = json.load(open(a.mu))
    SP = M.steane({s: np.array(mu[s]) for s in 'XZ'})
    qr = SP.SL.qr
    tab = fin_table(qr.HX)
    Mr = np.array([[int(ch) for ch in s] for s in r['fin']], dtype=np.int64)
    Syn = (Mr @ qr.HX.T) % 3
    cand = np.flatnonzero(rej)
    Cc = SP.SL.codes(D[cand]) if len(cand) else {'X': [], 'Z': []}
    rec, exs, estc = [], [], []
    for k, i in enumerate(cand):
        e = tab[tuple(Syn[i])]
        if int(((Mr[i] - e) % 3) @ qr.xL % 3) != 1:
            continue
        info, post = SP.explain({'X': Cc['X'][k], 'Z': Cc['Z'][k]})
        if info['est_cat'] >= a.cap:
            continue
        rec.append(int(i)); exs.append(SP.extras(post)); estc.append(info['est_cat'])
    rec = np.array(rec, dtype=np.int64)
    print('rows %d prod_ok %d rule_rej %d recovered %d (%.0fs)' % (S, ok.sum(), len(cand), len(rec), time.time() - t0), flush=True)
    stats = dict(rows=int(S), prod_ok=int(ok.sum()), rule_rej=int(len(cand)), recovered=int(len(rec)), place=a.place)

    def keys(ix):
        return [D[i].tobytes() + r['fx'][i].tobytes() + r['fz'][i].tobytes() for i in ix]

    bad_list = []
    for name, ix, ex in (('prod', np.flatnonzero(ok), None), ('rec', rec, exs)):
        if not len(ix):
            stats[name] = dict(rows=0)
            continue
        kk = keys(ix)
        first, inv = {}, np.zeros(len(ix), np.int64)
        for j, k_ in enumerate(kk):
            inv[j] = first.setdefault(k_, len(first))
        seen = {}
        for j in range(len(ix)):
            if inv[j] not in seen:
                seen[inv[j]] = j
        uq = np.array([seen[u] for u in range(len(first))], dtype=np.int64)
        iu = ix[uq]
        exu = [ex[j] for j in uq] if ex is not None else [[] for _ in uq]
        t1 = time.time()
        o, _ = M.grow(D[iu], r['fx'][iu], r['fz'][iu], r['psi'][iu], 1, exu, xw=(name == 'rec'))
        # per-row fidelities from the unique decisions and each row's own psi
        aX = (o['obsX'] ^ o['pX'])[inv]
        bP = (o['obsZ'] ^ o['pZ'])[inv]
        pZm, gZm = wdec(np.minimum(np.where(np.isfinite(o['WpZ']), o['WpZ'], INF), np.where(np.isfinite(o['WtZ']), o['WtZ'], INF)))
        bM = (o['obsZ'] ^ pZm)[inv]
        psi = r['psi'][ix]
        Fp = fidelity(psi, aX, bP)
        Fm = fidelity(psi, aX, bM)
        gX, gZ = o['gX'][inv], o['gZ'][inv]
        kp = np.minimum(gX, gZ)
        km = np.minimum(gX, gZm[inv])
        st = dict(rows=int(len(ix)), unique=int(len(uq)), seconds=round(time.time() - t1, 1),
                  bad_prod=int(((1 - Fp > 1e-6) & (kp > 0)).sum()), bad_ZM=int(((1 - Fm > 1e-6) & (km > 0)).sum()),
                  fail_prod_any=int((1 - Fp > 1e-6).sum()), fail_ZM_any=int((1 - Fm > 1e-6).sum()),
                  key0_ZM=int((km <= 0).sum()), ovZ=int(o['ovZ'][inv].sum()), ovX=int(o['ovX'][inv].sum()))
        if name == 'rec':
            same = o['pXB'] == o['pX']
            gXW = np.where(same, np.minimum(o['gX'], o['gXB']), np.minimum(o['gX'], -o['gXB']))[inv]
            kx = np.minimum(gXW, gZm[inv])
            st.update(bad_ZM_XW=int(((1 - Fm > 1e-6) & (kx > 0)).sum()), xw_decision_differs=int((~same)[inv].sum()))
            ec = np.array(estc)
            for t in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2, a.cap):
                st['est_cat<=%.0e' % t] = [int((ec <= t).sum()), int(((ec <= t) & (1 - Fm > 1e-6) & (km > 0)).sum())]
        for j in np.flatnonzero(((1 - Fm > 1e-6) & (km > 0)) | ((1 - Fp > 1e-6) & (kp > 0))):
            i = ix[j]
            if len(bad_list) < 200:
                bad_list.append(dict(set=name, row=int(i), meta=r['meta'][i] if r['meta'] else None, Fp=float(Fp[j]),
                                     Fm=float(Fm[j]), gX=float(gX[j]), gZ=float(gZ[j]), gZm=float(gZm[inv[j]]),
                                     det=np.flatnonzero(D[i]).tolist()[:40]))
        stats[name] = st
        print(name, json.dumps(st), flush=True)
    stats['bad'] = bad_list
    stats['seconds'] = round(time.time() - t0, 1)
    json.dump(stats, open(a.out, 'w'), indent=1)


def run_gcensus(a):
    """R3G's gcensus.py for set 3a: every distinct single error mechanism of the growth circuit (per sector, the
    decoders' standalone growth DEM), noiseless pass, decoded by XSW (X) and joint matching, ZT, ZM (Z)."""
    t0 = time.time()
    work = a.work or os.path.join(os.path.dirname(os.path.abspath(a.out)), 'gwork')
    M = Models(a.pir, a.q, a.noise, a.p, work, place=a.place, xw=False)
    import zsplit_t
    A = M.A
    ndg = len(M.G.dets)
    res = dict(place=a.place)
    for s in 'XZ':
        circ, sel = M.G.standalone_circuit(s)
        sel = np.array(sel, dtype=np.int64)
        dem = circ.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True, flatten_loops=True)
        rows, obs = [], []
        for inst in dem.flattened():
            if inst.type != 'error':
                continue
            ds, ob = [], 0
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    ds.append(t.val)
                elif t.is_logical_observable_id():
                    ob ^= 1
            rows.append(ds)
            obs.append(ob)
        N = len(rows)
        I = np.zeros((N, ndg), dtype=np.uint8)
        for i in range(N):
            for k in rows[i]:
                I[i, sel[k]] ^= 1
        ob = np.array(obs, dtype=np.uint8)
        D0 = np.zeros((N, A.ndet), dtype=np.uint8)
        u, iv = M._handover(M.IM[s], A.m[s], D0, I)
        nR = (iv | u).sum(axis=1)
        out = dict(n_mech=N, Rmax=int(nR.max()), R_gt6=int((nR > 6).sum()), n_nontrivial_obs=int(ob.sum()))
        if s == 'X':
            pX, gX, info = batched(M.XSW.decode, N, D0, I, u, exs=[[] for _ in range(N)])
            out['fail_prod'] = int((pX != ob).sum())
        else:
            sz = M.JZ.syndromes('Z', D0, I)
            pZ, gZ, WpZ = batched(lambda s_: zsplit_t.decode_gap_w(M.JZ.m['Z'], s_), N, sz)
            M.ZS.wcache = {}
            pZt, gZt, zinfo = batched(M.ZS.decode, N, D0, I, u, exs=[[] for _ in range(N)])
            pZm, _ = wdec(np.minimum(WpZ, zinfo['W']))
            out.update(fail_prod=int((pZ != ob).sum()), fail_ZT=int((pZt != ob).sum()), fail_ZM=int((pZm != ob).sum()))
        res[s] = out
        print(s, json.dumps(out), '%.0fs' % (time.time() - t0), flush=True)
    res['seconds'] = round(time.time() - t0, 1)
    json.dump(res, open(a.out, 'w'))


def main():
    ap = argparse.ArgumentParser()
    sub = ap.add_subparsers(dest='mode', required=True)
    c = sub.add_parser('chunk')
    c.add_argument('tag'); c.add_argument('pir'); c.add_argument('q'); c.add_argument('noise')
    c.add_argument('--p', default='0.001'); c.add_argument('--place', default='base'); c.add_argument('--no-rec', action='store_true')
    c.add_argument('--no-xw', action='store_true'); c.add_argument('--out'); c.add_argument('--work'); c.add_argument('--limit', type=int, default=0)
    c.add_argument('--force', action='store_true'); c.add_argument('--cand'); c.add_argument('--only', choices=['prod', 'rec'])
    c.add_argument('--rec-min-db', type=float, default=-1e9, help='grow only recovered shots whose pass-side key reaches it')
    s = sub.add_parser('census')
    s.add_argument('dump'); s.add_argument('pir'); s.add_argument('q'); s.add_argument('noise'); s.add_argument('mu'); s.add_argument('out')
    s.add_argument('--cap', type=float, default=0.05); s.add_argument('--p', default='0.001'); s.add_argument('--place', default='base')
    s.add_argument('--work')
    g = sub.add_parser('gcensus')
    g.add_argument('pir'); g.add_argument('q'); g.add_argument('noise'); g.add_argument('out')
    g.add_argument('--p', default='0.001'); g.add_argument('--place', default='base'); g.add_argument('--work')
    a = ap.parse_args()
    {'chunk': run_chunk, 'census': run_census, 'gcensus': run_gcensus}[a.mode](a)


if __name__ == '__main__':
    main()
