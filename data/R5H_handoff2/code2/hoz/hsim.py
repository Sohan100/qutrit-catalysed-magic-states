"""Exact sequential composition: pass shots -> hand-off into the 15 x 15 surface code (agent G12, version 2).

For every pass shot that passed the catalyst-side checks, the outer-code frame (fx, fz) of the engine record is
injected on the source data after the noiseless source-state prefix, and the hand-off (hbuild.py, variant 'sim')
runs in stim.FlipSimulator with its own noise.  Each of the r cats comes from an offline factory: the factory circuit
(chain + verification, with the same noise model) is sampled until its verification passes, and the cat's Pauli frame
is injected right after the noiseless GHZ preparation at A_j (exact rejection sampling of an independent block).
The source checks measured by the hand-off are compared with the pass's last noisy round:
  m_last(s) = D_final(s) xor synd_s(fx, fz)   (verified on the PIR: the ideal round records equal synd_s(fx, fz)).
The target is decoded by matching with a complementary gap (hdecode.py, error model from variant 'model').
Logical error of the output: a = obs0 + predX_target + predX_pass, b = obs1 + predZ_target + predZ_pass,
F = post.decoders.fidelity(psi, a, b).

Rules (both evaluated on every shot, see rule_masks):
  simple  strict post-selection on every source-side and cat detector of the hand-off (SRC0, SRCF, SRC, CAT):
          D' = 0, and no target column crossing between two CZs.  Pass decode: the stored one when D_final = 0,
          else re-decoded with a zero final round.
  better  strict post-selection on SRC and SRCF (D'_X = 0); the cat parities must equal the target decoder's
          crossing labels; D'_Z = SRC0 + m_last is the pass decoder's final Z round: stored decode where
          D'_Z = D_final_Z, else the X sector is re-decoded with D'_Z.
"""
import gzip, json, math, os, sys, time
import numpy as np
import stim
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
PROTOSIM = (os.environ.get('PROTOSIM') or ('@QCAT_ROOT@/root/home/claude/work/protosim' if os.path.isdir('@QCAT_ROOT@/root/home/claude/work/protosim') else os.getcwd()))
if PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)
from post.decoders import fidelity  # noqa: E402
import hbuild, hdecode  # noqa: E402


def q_of_gap(g):
    return 1.0 / (1.0 + 10.0 ** (np.asarray(g, float) / 10.0))


def final_det_ids(pir_pass, nz, nx):
    m = json.load(open(pir_pass[:-4] + '.meta.json'))
    ch = m['meta']['protocol']['chains']
    fz = []; fxs = []
    for a in range(nz):
        e = ch['Z|%d' % a][-1]
        assert e[1] == 'FINAL', e
        fz.append(int(e[0]))
    for a in range(nx):
        e = ch['X|%d' % a][-1]
        assert e[1] == 'FINAL', e
        fxs.append(int(e[0]))
    return np.array(fz), np.array(fxs)


def bits(s):
    return np.frombuffer(s.encode(), dtype=np.uint8) - 48


class PassShotsBB:
    """OK shots of one set-2 chunk: <tag>.jsonl(.gz) rows, <tag>.jsonl.bb6.npz decode, <tag>.engine.json totals."""
    def __init__(self, stem, W=20, limit=None):
        z = np.load(stem + '.jsonl.bb6.npz')
        self.n_total = int(json.load(open(stem + '.engine.json'))['agg']['shots'])
        idx = z['idx']
        sel = np.arange(len(idx)) if limit is None else np.arange(min(limit, len(idx)))
        idx = idx[sel]
        want = set(int(i) for i in idx)
        rows = {}
        k = 0
        f = stem + '.jsonl.gz' if os.path.exists(stem + '.jsonl.gz') else stem + '.jsonl'
        op = gzip.open if f.endswith('.gz') else open
        with op(f, 'rt') as fh:
            for line in fh:
                d = json.loads(line)
                if d.get('st') not in ('accepted', 'completed') or 'fin' not in d:
                    continue
                if k in want:
                    rows[k] = (d['fx'], d['fz'], d['psi'], d.get('det', []), d.get('s'))
                k += 1
        self.n_rows = k
        self.idx = idx
        self.fx = np.array([bits(rows[int(i)][0]) for i in idx], dtype=np.uint8)
        self.fz = np.array([bits(rows[int(i)][1]) for i in idx], dtype=np.uint8)
        self.psi = np.array([[r[2][0] + 1j * r[2][1], r[2][2] + 1j * r[2][3]] for r in (rows[int(i)] for i in idx)])
        self.det = [rows[int(i)][3] for i in idx]
        self.shot = np.array([rows[int(i)][4] for i in idx])
        self.F = z['F'][sel]
        self.zX = z['zX'][sel]; self.zZ = z['zZ'][sel]; self.wX = z['wX'][sel]; self.wZ = z['wZ'][sel]
        self.pwX = z['pwX'][sel]; self.pwZ = z['pwZ'][sel]
        self.predX = (self.zX[:, 1] > self.zX[:, 0]).astype(np.uint8)
        self.predZ = (self.zZ[:, 1] > self.zZ[:, 0]).astype(np.uint8)
        self.W = W
        self.est = est_bb(self.pwX, self.pwZ, self.wX, self.wZ, W)


def est_bb(pwX, pwZ, wX, wZ, W=20):
    e = 0.75 * np.minimum(pwX, 0.5) + np.minimum(pwZ, 0.5)
    if W is not None:
        w0X = np.min(wX, axis=1); w0Z = np.min(wZ, axis=1)
        e = np.where((w0X <= W) & (w0Z <= W), e, np.inf)
    return e


class PassShotsSet1:
    """Strict-accepted shots of a set-1 engine run (jsonl or jsonl.gz, rows with st == 'accepted')."""
    def __init__(self, jsonl, engine_json, limit=None):
        self.n_total = int(json.load(open(engine_json))['agg']['shots'])
        op = gzip.open if jsonl.endswith('.gz') else open
        fx, fz, psi, F, sh = [], [], [], [], []
        with op(jsonl, 'rt') as fh:
            for line in fh:
                if '"accepted"' not in line:
                    continue
                d = json.loads(line)
                if d.get('st') != 'accepted':
                    continue
                fx.append(bits(d['fx'])); fz.append(bits(d['fz']))
                p = d['psi']; psi.append([p[0] + 1j * p[1], p[2] + 1j * p[3]]); F.append(d.get('F', np.nan))
                sh.append(d.get('s'))
                if limit and len(fx) >= limit:
                    break
        n = len(fx)
        self.fx = np.array(fx, dtype=np.uint8).reshape(n, -1)
        self.fz = np.array(fz, dtype=np.uint8).reshape(n, -1)
        self.psi = np.array(psi).reshape(-1, 2)
        self.F = np.array(F)
        self.shot = np.array(sh)
        self.idx = np.arange(n)
        self.det = [[] for _ in range(n)]
        self.predX = np.zeros(n, dtype=np.uint8); self.predZ = np.zeros(n, dtype=np.uint8)
        self.est = np.zeros(n)


class Handoff:
    def __init__(self, pir_pass, circ_dir, verbose=True):
        H = hbuild.build_handoff(pir_pass, circ_dir)
        self.H = H
        self.meta = H['meta']; self.src = H['src']
        self.sim_c, self.npre, self.seg = H['sim']
        self.noiseless_c, self.npre_n, self.seg_n = H['noiseless']
        self.model_c = H['model'][0]
        self.catf = H['cat_factory']
        self.nq = self.sim_c.num_qubits
        self.dec = hdecode.TargetDecoder(self.model_c, self.meta, verbose=verbose)
        cls = np.array(self.meta['det_class'])
        self.cls = cls
        self.i_src = np.flatnonzero(cls == 'SRC'); self.i_cat = np.flatnonzero(cls == 'CAT')
        self.i_src0 = np.array([k for k, _, _ in self.meta['src0']], dtype=int)
        self.c_src0 = np.array([a for _, _, a in self.meta['src0']], dtype=int)
        self.i_srcf = np.array([k for k, _, _ in self.meta['srcf']], dtype=int)
        self.c_srcf = np.array([a for _, _, a in self.meta['srcf']], dtype=int)
        self.HZ = np.array(self.src['HZ'], dtype=np.uint8); self.HX = np.array(self.src['HX'], dtype=np.uint8)
        self.fin_z, self.fin_x = final_det_ids(pir_pass, len(self.HZ), len(self.HX))
        self.sd = np.array(self.meta['sd']); self.cq = np.array(self.meta['cq'])
        # agent R5H: cat register of each repetition (two alternate under HANDOFF_UC=1)
        self.cq_reps = [np.array(x) for x in self.meta.get('cq_reps', [self.meta['cq']] * self.meta['r'])]
        self.r = self.meta['r']
        self.N = len(self.cq)
        self.fac_stats = [0, 0]      # attempts, successes
        # volume bookkeeping (paper convention: live qubits per compiled tick, an attempt stops counting at its first
        # rejecting event): compiled tick of every main-circuit detector, cumulative live qubits, compiled tick of CZ_j
        pm = json.load(open(self.meta['pir'][:-4] + '.meta.json'))
        live = np.array(pm['live_counts']).reshape(len(pm['live_counts']), -1).sum(axis=1)
        self.c_end = len(live)
        self.cum = np.concatenate([[0], np.cumsum(live)]).astype(np.int64)
        self.det_tick = np.array(pm['det_tick'], dtype=np.int64)
        tags0 = [t[0] for t in pm['det_tags']]
        ids = self.meta.get('det_ids')          # agent R5H: PIR detector ids in stim order (uncompute circuits)
        if ids is not None and list(ids) != list(range(len(ids))):
            self.det_tick = self.det_tick[np.array(ids, dtype=np.int64)]
            tags0 = [tags0[i] for i in ids]
        assert tags0 == list(self.cls[:len(self.det_tick)])
        tick_orig = np.array(pm['tick_orig'])
        self.compA = np.array([int(np.searchsorted(tick_orig, self.meta['A'][j])) for j in range(1, self.r + 1)])
        self.cat_ticks = self.meta['factory']['qubit_ticks']

    # ---------------------------------------------------------------- pass-side bookkeeping
    def dfinal(self, dets):
        S = len(dets)
        dz = np.zeros((S, len(self.HZ)), dtype=np.uint8); dx = np.zeros((S, len(self.HX)), dtype=np.uint8)
        pz = {int(d): a for a, d in enumerate(self.fin_z)}; px = {int(d): a for a, d in enumerate(self.fin_x)}
        for i, dl in enumerate(dets):
            for d in dl:
                d = int(d)
                if d in pz:
                    dz[i, pz[d]] = 1
                elif d in px:
                    dx[i, px[d]] = 1
        return dz, dx

    # ---------------------------------------------------------------- cat factory
    def cats(self, B, rng_seed):
        """B verified cats: (xs, zs) bool arrays (B, N) of the cat frame at delivery."""
        out_x = []; out_z = []; got = 0
        k = 0
        while got < B:
            nb = max(256, int((B - got) * 1.6) + 64)
            sim = stim.FlipSimulator(batch_size=nb, num_qubits=self.catf.num_qubits, seed=rng_seed * 7919 + k)
            sim.do(self.catf)
            xs, zs, _, ds, _ = sim.to_numpy(output_xs=True, output_zs=True, output_detector_flips=True)
            ok = ~ds.any(axis=0)
            self.fac_stats[0] += nb; self.fac_stats[1] += int(ok.sum())
            out_x.append(xs[:self.N, ok].T); out_z.append(zs[:self.N, ok].T)
            got += int(ok.sum()); k += 1
        return np.concatenate(out_x)[:B], np.concatenate(out_z)[:B]

    # ---------------------------------------------------------------- simulation
    def run(self, fx, fz, seed, batch=4096, noiseless=False):
        circ, npre, seg = (self.noiseless_c, self.npre_n, self.seg_n) if noiseless else (self.sim_c, self.npre, self.seg)
        S = len(fx)
        dets = []; obss = []
        for b0 in range(0, S, batch):
            b1 = min(S, b0 + batch); B = b1 - b0
            sim = stim.FlipSimulator(batch_size=B, num_qubits=self.nq, seed=seed * 1000003 + b0)
            sim.do(circ[:npre])
            mx = np.zeros((self.nq, B), dtype=bool); mz = np.zeros((self.nq, B), dtype=bool)
            mx[self.sd, :] = fx[b0:b1].T.astype(bool)
            mz[self.sd, :] = fz[b0:b1].T.astype(bool)
            sim.broadcast_pauli_errors(pauli='X', mask=mx)
            sim.broadcast_pauli_errors(pauli='Z', mask=mz)
            cur = npre
            for j, s in enumerate(seg):
                sim.do(circ[cur:s])
                cur = s
                if not noiseless:
                    cx, cz = self.cats(B, seed * 131 + j * 17 + b0)
                    mx = np.zeros((self.nq, B), dtype=bool); mz = np.zeros((self.nq, B), dtype=bool)
                    mx[self.cq_reps[j], :] = cx.T; mz[self.cq_reps[j], :] = cz.T
                    sim.broadcast_pauli_errors(pauli='X', mask=mx)
                    sim.broadcast_pauli_errors(pauli='Z', mask=mz)
            sim.do(circ[cur:])
            dets.append(sim.get_detector_flips().T.astype(np.uint8))
            obss.append(sim.get_observable_flips().T.astype(np.uint8))
        return np.concatenate(dets), np.concatenate(obss)

    def process(self, shots, seed, noiseless=False, decode_all=False):
        t0 = time.time()
        det, obs = self.run(shots.fx, shots.fz, seed, noiseless=noiseless)
        t1 = time.time()
        dz, dx = self.dfinal(shots.det)
        sz = (shots.fx.astype(np.int64) @ self.HZ.T.astype(np.int64)) % 2
        sx = (shots.fz.astype(np.int64) @ self.HX.T.astype(np.int64)) % 2
        mz = dz ^ sz.astype(np.uint8); mxl = dx ^ sx.astype(np.uint8)
        dpz = np.zeros_like(dz); dpx = np.zeros_like(dx)
        dpz[:, self.c_src0] = det[:, self.i_src0] ^ mz[:, self.c_src0]
        dpx[:, self.c_srcf] = det[:, self.i_srcf] ^ mxl[:, self.c_srcf]
        ps_src = det[:, self.i_src].any(axis=1); ps_cat = det[:, self.i_cat].any(axis=1)
        # the target is decoded where it can matter (source rounds quiet) unless decode_all
        sel = np.arange(len(det)) if decode_all else np.flatnonzero(~ps_src)
        S = len(det)
        predXt = np.zeros(S, np.uint8); predZt = np.zeros(S, np.uint8)
        gXt = np.full(S, np.nan); gZt = np.full(S, np.nan)
        labs = np.zeros((S, len(self.i_cat)), np.uint8); decoded = np.zeros(S, bool); decoded[sel] = True
        if len(sel):
            a_, g_, l_ = self.dec.decode(det[sel], 'Z'); predXt[sel] = a_; gXt[sel] = g_; labs[sel] = l_
            a_, g_, _ = self.dec.decode(det[sel], 'X'); predZt[sel] = a_; gZt[sel] = g_
        # the cat parities must equal the parities of the column crossings the target decoder put in each interval
        cat_ok = decoded & (labs == det[:, self.i_cat]).all(axis=1)
        lab_zero = decoded & ~labs.any(axis=1)
        t2 = time.time()
        # volume: first rejecting event per rule (simple: SRC, CAT, D'_Z != 0, D'_X != 0; better: SRC, CAT, D'_X != 0)
        big = 1 << 40
        def first(flags, ticks):
            return np.where(flags.astype(bool), ticks[None, :], big).min(axis=1) if flags.shape[1] else np.full(S, big)
        t_s = first(det[:, self.i_src], self.det_tick[self.i_src])
        t_c = first(det[:, self.i_cat], self.det_tick[self.i_cat])
        t_z = first(dpz[:, self.c_src0], self.det_tick[self.i_src0])
        t_x = first(dpx[:, self.c_srcf], self.det_tick[self.i_srcf])
        vol = {}
        # simple: SRC, CAT, D'_Z, D'_X reject when they fire; better: SRC and D'_X (cat parities are checked
        # against the target decoder at the end)
        for rule, tt in (('simple', np.minimum.reduce([t_s, t_c, t_z, t_x])), ('better', np.minimum(t_s, t_x))):
            stop = np.where(tt >= big, self.c_end, np.minimum(tt + 1, self.c_end))
            vol[rule] = (self.cum[stop], (self.compA[None, :] < stop[:, None]).sum(axis=1).astype(np.uint8))
        ah = obs[:, 0] ^ predXt; bh = obs[:, 1] ^ predZt
        out = dict(idx=shots.idx, shot=shots.shot, est_pass=shots.est, F_pass=shots.F,
                   predX_pass=shots.predX, predZ_pass=shots.predZ, ps_src=ps_src, ps_cat=ps_cat,
                   dfin_z=dz, dfin_x=dx, dp_z=dpz, dp_x=dpx, cat_ok=cat_ok, lab_zero=lab_zero,
                   cat_obs=det[:, self.i_cat].astype(np.uint8), cat_lab=labs,
                   obs0=obs[:, 0], obs1=obs[:, 1], predX_t=predXt, predZ_t=predZt, gapX_t=gXt, gapZ_t=gZt,
                   est_t=0.75 * q_of_gap(gXt) + q_of_gap(gZt), a_h=ah, b_h=bh,
                   F_stored=fidelity(shots.psi, ah ^ shots.predX, bh ^ shots.predZ),
                   psi=shots.psi, timing=np.array([t1 - t0, t2 - t1]),
                   n_total=shots.n_total, fac=np.array(self.fac_stats), det=det, obs=obs)
        for rule, (vm, nc) in vol.items():
            out[rule + '_Vmain'] = vm; out[rule + '_ncat'] = nc
        return out


def rule_masks(o):
    """Acceptance by the hand-off part and which pass sectors keep the stored decode, per rule.
    simple: SRC and CAT strict, D' = 0 in both sectors, and the target decoder puts no column crossing between two
            CZs (its cat-parity labels are zero, as the measured cat parities are).
    better: SRC strict and D'_X = 0 (the readout's X checks equal the pass's last noisy round: Z hooks of the
            hand-off's Z-check rounds reach the readout undetected, so the Z sector stays strict); D'_Z (R_0 vs m_last)
            is the pass decoder's final Z round (no X hooks: the hand-off has no X-check rounds); the measured cat
            parities equal the target decoder's labels (a single X fault on the target column between two CZs is
            corrected, not rejected)."""
    ps_src = o['ps_src']
    dfz0 = ~o['dfin_z'].any(axis=1); dfx0 = ~o['dfin_x'].any(axis=1)
    dpz0 = ~o['dp_z'].any(axis=1); dpx0 = ~o['dp_x'].any(axis=1)
    eqz = ~(o['dp_z'] ^ o['dfin_z']).any(axis=1)
    return dict(simple=dict(acc=~ps_src & ~o['ps_cat'] & o['lab_zero'] & dpz0 & dpx0, keepX=dfz0, keepZ=dfx0,
                            newfin=dict(X='zero', Z='zero')),
                better=dict(acc=~ps_src & o['cat_ok'] & dpx0, keepX=eqz, keepZ=dfx0,
                            newfin=dict(X='dprime', Z='zero')))
