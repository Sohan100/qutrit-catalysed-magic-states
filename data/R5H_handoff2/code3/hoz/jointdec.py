"""Joint decoder of the set-2 pass and the hand-off's source rounds (agent B_handoff2, decoder study round 1).

The production pass decoder (post/bbpass.py: BP+OSD seed, round-sliced decoder with loop sums, exact ILP fallback)
runs on an extended detector error model per sector:

  sector X (X errors, Z checks): the pass's mirror model (SoftBB) whose FINAL rows now hold D'_Z = R_0 xor m_last,
     followed by the hand-off rounds SRC_1, CAT_2, SRC_2, CAT_3, ..., SRC_{r-1}, CAT_r as new slices.  SRC_j are the
     detectors R_j vs R_{j-1}; CAT_{j+1} is the cat parity mu_j xor mu_{j+1} minus the target decoder's crossing label
     of interval j (zero on every shot that passes the label check of the 'better' rule).  Observable: the X error of
     Zbar_src up to CZ_1 (pass frame plus hand-off faults before CZ_1), which is what obs0 of the hand-off adds on the
     source side; kappa_1 (a flip of mu_1) enters as a CAT_2 + observable mechanism.
  sector Z (Z errors, X checks): the pass's mirror model whose FINAL rows hold D'_X = (readout X checks) xor m_last.
     Every source-side Z fault of the hand-off, including the hooks of the Z-check ancillas of R_0..R_{r-1} and the
     source part of the delivered cats' bit flips, is a single-slice mechanism of that final slice.

Hand-off mechanisms come from stim's error model of the 'sim' circuit (cats noiseless in the circuit) and from every
single fault of the cat factory that passes verification (its bit-flip pattern and phase injected at each repetition,
the source part only).  The target keeps its own matching decoder (hdecode.py) and the label check.
"""
import collections, json, math, os, sys, time
import numpy as np
import stim

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def _protosim_root():
    for c in (os.environ.get('PROTOSIM'), '@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim', os.getcwd()):
        if c and os.path.isdir(c):
            return c
    raise RuntimeError('protosim not found')


PROTOSIM = _protosim_root()
if PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)

from scipy.sparse import csc_matrix, hstack, vstack, identity  # noqa: E402
from post.hypergap import HyperGap  # noqa: E402
from post.slicedec import SliceDecoder  # noqa: E402
from post.bbpass import BBPass, det_rounds  # noqa: E402
from post.softbb import SoftBB  # noqa: E402

INF = float('inf')
VERSION = 'v2'


class ExtHG(HyperGap):
    """HyperGap built from an explicit mechanism dictionary {(rows tuple, obs): p} (rows already in model order)."""
    def __init__(self, mech, nd, lam_row=None, max_slack=40):
        self.keep = np.arange(nd, dtype=np.int64)
        self.lam_row = lam_row
        self.mech = sorted(mech.items(), key=lambda kv: (kv[0][0], kv[0][1]))
        ne = len(self.mech)
        self.nd, self.ne = nd, ne
        rows, cols = [], []
        Lv = np.zeros(ne, dtype=np.uint8)
        pri = np.zeros(ne)
        self.dets_of = []
        for j, ((dd, o), p) in enumerate(self.mech):
            for x in dd:
                rows.append(x); cols.append(j)
            Lv[j] = o
            pri[j] = min(max(p, 1e-300), 0.5 - 1e-12)
            self.dets_of.append(np.array(dd, dtype=np.int64))
        self.H = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(nd, ne))
        self.Hb = self.H.astype(np.uint8).tocsr()
        self.L = Lv
        self.p = pri
        self.w = np.log((1 - pri) / pri)
        lj = np.flatnonzero(Lv)
        Lr = csc_matrix((np.ones(len(lj)), ([0] * len(lj), lj)), shape=(1, ne))
        self.A = vstack([hstack([self.H, -2 * identity(nd, format='csc'), csc_matrix((nd, 1))]),
                         hstack([Lr, csc_matrix((1, nd)), -2 * csc_matrix(np.ones((1, 1)))])]).tocsr()
        self.max_slack = max_slack
        self.cache = {}
        self.nsolve = 0
        self._h = None


class MSliceDecoder(SliceDecoder):
    """SliceDecoder whose per-round tables live in .npy files opened with mmap (shared page cache between the
    processes of one point); built under a lock by the first process."""
    def tables(self, cache_path=None, verbose=True):
        self.S = []; self.M = []
        for r in range(self.R):
            n = self.nbits[r]
            size = (1 << n) * self.nlab
            fS = '%s.r%d.S.npy' % (cache_path, r); fM = '%s.r%d.M.npy' % (cache_path, r)
            if not (os.path.exists(fS) and os.path.exists(fM)):
                t0 = time.time()
                S = np.zeros(size); M = np.full(size, np.float32(1e30), dtype=np.float32)
                S[0] = 1.0; M[0] = 0.0
                ar = np.arange(size, dtype=np.int64)
                for (j, fpv, lab) in self.single[r]:
                    idx = (fpv * self.nlab) | lab
                    perm = ar ^ idx
                    odds = math.exp(self.lo[j])
                    S = S + odds * S[perm]
                    np.minimum(M, M[perm] + np.float32(self.w[j]), out=M)
                np.save(fS + '.tmp.npy', S); np.save(fM + '.tmp.npy', M)
                store = os.environ.get('B_TABLE_STORE')
                if store:
                    # agent R5H: identical tables of other configurations (r, cat readout) are hard links into a
                    # content-addressed store, so a new configuration adds only the tables that differ
                    import hashlib
                    os.makedirs(store, exist_ok=True)
                    for tmp_, fin_ in ((fS + '.tmp.npy', fS), (fM + '.tmp.npy', fM)):
                        h = hashlib.md5(open(tmp_, 'rb').read()).hexdigest()
                        st = os.path.join(store, h + '.npy')
                        if os.path.exists(st):
                            os.remove(tmp_)
                            os.link(st, fin_ + '.lnk'); os.replace(fin_ + '.lnk', fin_)
                        else:
                            os.link(tmp_, st); os.replace(tmp_, fin_)
                else:
                    os.replace(fS + '.tmp.npy', fS); os.replace(fM + '.tmp.npy', fM)
                del S, M
                if verbose:
                    print('  joint slice table round %d: %d bits, %d single-slice mechanisms, %.1fs' % (
                        r, n, len(self.single[r]), time.time() - t0), flush=True)
            self.S.append(np.load(fS, mmap_mode='r'))
            self.M.append(np.load(fM, mmap_mode='r'))


def _lock(path, stale=3600):
    while True:
        try:
            fd = os.open(path, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.close(fd)
            return
        except FileExistsError:
            try:
                if time.time() - os.path.getmtime(path) > stale:
                    os.remove(path)
            except OSError:
                pass
            time.sleep(2)


def merge_p(a, b):
    return a + b - 2 * a * b


def cat_patterns(H):
    """Single faults of the cat factory that pass verification: {(flipped cat positions (relative to qubit 0), phase):
    probability}."""
    fac = H.catf.copy()
    N = H.N
    for i in range(1, N):
        fac.append('MPP', [stim.target_z(0), stim.target_combiner(), stim.target_z(i)])
        fac.append('OBSERVABLE_INCLUDE', [stim.target_rec(-1)], i - 1)
    tg = []
    for i in range(N):
        tg += [stim.target_x(i), stim.target_combiner()]
    fac.append('MPP', tg[:-1]); fac.append('OBSERVABLE_INCLUDE', [stim.target_rec(-1)], N - 1)
    out = {}
    for inst in fac.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True).flattened():
        if inst.type != 'error':
            continue
        if any(t.is_relative_detector_id() for t in inst.targets_copy()):
            continue
        ob = sorted(t.val for t in inst.targets_copy() if t.is_logical_observable_id())
        if not ob:
            continue
        flips = tuple(o + 1 for o in ob if o < N - 1)
        ph = int((N - 1) in ob)
        key = (flips, ph)
        out[key] = merge_p(out.get(key, 0.0), inst.args_copy()[0])
    return out


def inject_response(H, j, xq=(), zq=()):
    """Detectors and observables flipped in the noiseless hand-off by X on cat positions xq and Z on cat positions zq
    of the cat delivered at repetition j (0-based)."""
    circ, npre, seg = H.noiseless_c, H.npre_n, H.seg_n
    sim = stim.FlipSimulator(batch_size=1, num_qubits=H.nq, seed=3, disable_stabilizer_randomization=True)
    sim.do(circ[:npre]); cur = npre
    for jj, s in enumerate(seg):
        sim.do(circ[cur:s]); cur = s
        if jj == j:
            for i in xq:
                sim.broadcast_pauli_errors(pauli='X', mask=np.eye(H.nq, 1, -int(H.cq_reps[j][i]), dtype=bool))
            for i in zq:
                sim.broadcast_pauli_errors(pauli='Z', mask=np.eye(H.nq, 1, -int(H.cq_reps[j][i]), dtype=bool))
    sim.do(circ[cur:])
    return (tuple(np.flatnonzero(sim.get_detector_flips()[:, 0]).tolist()),
            tuple(np.flatnonzero(sim.get_observable_flips()[:, 0]).tolist()))


class JointModel:
    """Extended per-sector models and decoders.  H: hsim.Handoff (built on the same pass PIR)."""
    def __init__(self, pir, H, q, table_dir, k=2, cmax=24, lib_fmax=55.0, lib_gmax=35.0, verbose=True,
                 osd_order=10):
        t0 = time.time()
        self.pir, self.H, self.q = pir, H, q
        self.A = A = SoftBB(pir, lam_soft=q)
        wmeta = json.load(open(pir[:-4] + '.meta.json'))
        det_tick = wmeta['det_tick']
        cls = H.cls
        self.r = r = H.r
        nz = len(H.HZ); nx = len(H.HX)
        sec_t = np.array(H.meta['det_sector'])
        is_tgtZ = (cls == 'TGT') & (sec_t == 'Z'); is_tgtX = (cls == 'TGT') & (sec_t == 'X')
        # hand-off detector -> (sector, extended row); SRC0 -> FINAL Z rows, SRCF -> FINAL X rows
        self.rowmap = {'X': {}, 'Z': {}}
        self.base = {}
        self.dround = {}
        self.models = {}
        notes = {}
        for s in 'XZ':
            d = A.dec[s]; m = A.m[s]
            dr = det_rounds(A, s, det_tick)
            srcs = [m.det_src[dd] for dd in d.keep]
            pirrow = {x[1]: i for i, x in enumerate(srcs) if x[0] == 'pir'}
            fin = H.fin_z if s == 'X' else H.fin_x
            finrows = np.array([pirrow[int(f)] for f in fin])
            self.base[s] = dict(nd=d.nd, finrows=finrows, pir_ids=np.array([x[1] if x[0] == 'pir' else -1
                                                                             for x in srcs]))
            self.dround[s] = list(dr)
        # X sector new rows: per j = 1..r-1, SRC_j (nz rows) then CAT_{j+1} (1 row)
        ndX = A.dec['X'].nd
        Rp = max(self.dround['X']) + 1
        i_src = H.i_src.reshape(r - 1, nz)
        self.src_rows = np.zeros((r - 1, nz), dtype=np.int64); self.cat_rows = np.zeros(r - 1, dtype=np.int64)
        nxt = ndX
        for j in range(r - 1):
            for a in range(nz):
                self.rowmap['X'][int(i_src[j, a])] = nxt
                self.src_rows[j, a] = nxt
                self.dround['X'].append(Rp + 2 * j); nxt += 1
            self.rowmap['X'][int(H.i_cat[j])] = nxt
            self.cat_rows[j] = nxt
            self.dround['X'].append(Rp + 2 * j + 1); nxt += 1
        self.ndX = nxt
        for k_, a in zip(H.i_src0, H.c_src0):
            self.rowmap['X'][int(k_)] = int(self.base['X']['finrows'][a])
        for k_, a in zip(H.i_srcf, H.c_srcf):
            self.rowmap['Z'][int(k_)] = int(self.base['Z']['finrows'][a])
        self.ndZ = A.dec['Z'].nd
        # ---- hand-off mechanisms ('sim' circuit)
        dem = H.sim_c.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
        add = {'X': collections.defaultdict(float), 'Z': collections.defaultdict(float)}
        cnt = collections.Counter()
        isX = np.zeros(len(cls), bool); isZ = np.zeros(len(cls), bool)
        for kk in self.rowmap['X']:
            isX[kk] = True
        for kk in self.rowmap['Z']:
            isZ[kk] = True

        # agent R4H: gauge labels (Xbar_2..6 flips, observables 2..6 of the hand-off circuit) of the Z-sector mechanisms
        addg = collections.defaultdict(lambda: collections.defaultdict(float))

        def put(s, rows, o, p, g=None):
            key = (tuple(sorted(rows)), int(o))
            add[s][key] = merge_p(add[s].get(key, 0.0), p)
            if s == 'Z' and g is not None:
                addg[key][int(g)] += p

        def gbits(obs_):
            return sum(1 << (o_ - 2) for o_ in obs_ if 2 <= o_ <= 6)

        for inst in dem.flattened():
            if inst.type != 'error':
                continue
            p = inst.args_copy()[0]
            ds = set()
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    ds ^= {t.val}
            obs = set()
            for t in inst.targets_copy():
                if t.is_logical_observable_id():
                    obs ^= {t.val}
            ds = sorted(ds)
            # X part: SRC0/SRC/CAT rows, TGT_Z, obs0
            xr = [self.rowmap['X'][d_] for d_ in ds if isX[d_]]
            xt = any(is_tgtZ[d_] for d_ in ds)
            o0 = int(0 in obs)
            if xr or o0:
                if xt:
                    if any(cls[d_] in ('SRC0', 'SRC') for d_ in ds):
                        cnt['X_src_and_tgt'] += 1
                    cnt['X_target'] += 1       # target mechanisms (target decoder); CAT-only parts with TGT
                elif xr:
                    put('X', xr, o0, p); cnt['X_src'] += 1
                else:
                    cnt['X_obs_only'] += 1
            zr = [self.rowmap['Z'][d_] for d_ in ds if isZ[d_]]
            zt = any(is_tgtX[d_] for d_ in ds)
            o1 = int(1 in obs)
            if zr:
                if zt:
                    cnt['Z_src_and_tgt'] += 1
                put('Z', zr, o1, p, gbits(obs)); cnt['Z_src'] += 1
            elif o1 and not zt:
                cnt['Z_obs_only'] += 1
        # ---- delivered cats: bit flips on source partners (sector Z) and the phase (sector X), per repetition
        cd = H.meta['cat_design']
        srcpos = set(cd['src_pos'])
        pats = cat_patterns(H)
        self.n_cat_patterns = len(pats)
        N = H.N
        for (flips, ph), p in pats.items():
            # representative of the bit-flip pattern (X^N is a stabilizer of the cat): the one with the lighter target
            # part, which the target decoder corrects as a low-weight error; the source part is the rest
            comp = tuple(i for i in range(N) if i not in set(flips))
            nt_f = sum(1 for i in flips if i not in srcpos); nt_c = sum(1 for i in comp if i not in srcpos)
            if (nt_c, len(comp)) < (nt_f, len(flips)):
                flips = comp
            sflips = tuple(i for i in flips if i in srcpos)
            for j in range(r):
                if ph:
                    ds, ob = inject_response(H, j, zq=(0,))
                    xr = [self.rowmap['X'][d_] for d_ in ds if isX[d_]]
                    assert not any(isZ[d_] or cls[d_] == 'TGT' for d_ in ds), ds
                    put('X', xr, int(0 in ob), p); cnt['cat_phase'] += 1
                if sflips:
                    ds, ob = inject_response(H, j, xq=sflips)
                    zr = [self.rowmap['Z'][d_] for d_ in ds if isZ[d_]]
                    assert not any(isX[d_] or cls[d_] == 'TGT' for d_ in ds), ds
                    put('Z', zr, int(1 in ob), p, gbits(ob)); cnt['cat_flip_src'] += 1
        self.cnt = cnt
        # ---- merge with the pass models
        self.hg = {}; self.sd = {}; self.bp = {}; self.bpa = {}
        os.makedirs(table_dir, exist_ok=True)
        stem = os.path.basename(pir)[:-4]
        from ldpc import BpOsdDecoder
        self.addg = addg
        for s in os.environ.get('JOINT_SECTORS', 'XZ'):
            d = A.dec[s]
            mech = {}
            for (dd, o), p in d.mech:
                key = (tuple(int(x) for x in dd), int(o))
                mech[key] = merge_p(mech.get(key, 0.0), p)
            n_pass = len(mech)
            for key, p in add[s].items():
                if not key[0] and not key[1]:
                    continue
                mech[key] = merge_p(mech.get(key, 0.0), p)
            nd = self.ndX if s == 'X' else self.ndZ
            hg = ExtHG(mech, nd, lam_row=d.lam_row)
            self.hg[s] = hg
            if s == 'Z':
                self._gauge_labels(pir, A, hg, addg)
            drd = np.array(self.dround[s], dtype=np.int64)
            cache = os.path.join(table_dir, 'joint%s_%s_q%g_%s' % (VERSION, stem, q, s))
            lk = cache + '.lock'
            _lock(lk)
            try:
                sdx = MSliceDecoder(hg, drd, k=k, cmax=cmax, force_x0=True, verbose=verbose, cache_path=cache)
            finally:
                os.remove(lk)
            if lib_fmax:
                sdx.build_library(f_max=lib_fmax, verbose=verbose)
                sdx.g_max = lib_gmax
            self.sd[s] = sdx
            Hc = hg.H.tocsr().astype(np.uint8)
            self.bp[s] = BpOsdDecoder(Hc, error_channel=list(hg.p), max_iter=60, bp_method='minimum_sum',
                                      ms_scaling_factor=0.75, osd_method='osd_cs', osd_order=osd_order)
            Haug = vstack([hg.H.tocsr(), csc_matrix(np.asarray(hg.L, dtype=np.uint8).reshape(1, -1)).tocsr()]).tocsr()
            self.bpa[s] = BpOsdDecoder(Haug.astype(np.uint8), error_channel=list(hg.p), max_iter=60,
                                       bp_method='minimum_sum', ms_scaling_factor=0.75, osd_method='osd_cs',
                                       osd_order=osd_order)
            notes[s] = dict(nd=nd, ne=hg.ne, n_pass_mech=n_pass, n_handoff_mech=len(add[s]),
                            rounds=collections.Counter(drd.tolist()).most_common())
        self.notes = notes
        # a BBPass shell for decode_sector, _seed and _two_runs
        P = BBPass.__new__(BBPass)

        class _A:
            pass
        P.A = _A(); P.A.dec = self.hg
        P.sd = self.sd; P.bp = self.bp; P.bpa = self.bpa
        P.aug = True; P.seed_k = 1; P.seed_variants = True
        P.stats = dict(n=0, ilp_fallback={'X': 0, 'Z': 0}, check_n={'X': 0, 'Z': 0}, skipped={'X': 0, 'Z': 0},
                       seed_ok={'X': 0, 'Z': 0}, memo={'X': 0, 'Z': 0}, check_bad={'X': 0, 'Z': 0},
                       check_logpw={'X': [], 'Z': []})
        self.P = P
        self.t_init = time.time() - t0
        if verbose:
            print('JointModel %s: %s; hand-off mechanisms %s; %.0fs' % (stem, notes, dict(cnt), self.t_init),
                  flush=True)

    # ------------------------------------------------------------------ gauge labels (agent R4H)
    def _gauge_labels(self, pir, A, hg, addg):
        """Lg[j] = Xbar_2..6 flips (5-bit int) of Z mechanism j: pass mechanisms from the Z mirror with Xbar_2..6 as
        observables 1..5, hand-off and cat mechanisms from observables 2..6 of the hand-off circuit.  Merged keys whose
        members disagree keep the label of the larger probability (counted in gauge_conflict)."""
        import stim as _stim
        m = A.m['Z']
        XL = np.array(self.H.src['Xlog'], dtype=np.uint8)
        c6 = m.circuit.copy()
        for jg in range(1, XL.shape[0]):
            c6.append('OBSERVABLE_INCLUDE', [_stim.target_x(int(q_)) for q_ in np.flatnonzero(XL[jg])], jg)
        dem6 = c6.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
        d = A.dec['Z']
        row_of = {int(x): i for i, x in enumerate(d.keep)}
        passg = collections.defaultdict(lambda: collections.defaultdict(float))
        for inst in dem6.flattened():
            if inst.type != 'error':
                continue
            dset, o0, g = set(), 0, 0
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    dset ^= {t.val}
                elif t.is_logical_observable_id():
                    if t.val == 0:
                        o0 ^= 1
                    else:
                        g ^= 1 << (t.val - 1)
            dd = tuple(sorted(row_of[x] for x in dset if x in row_of))
            if not dd and not o0:
                continue
            passg[(dd, o0)][g] += inst.args_copy()[0]
        ne = hg.ne
        Lg = np.zeros(ne, dtype=np.int64)
        nconf = 0; pconf = 0.0
        for j, ((dd, o), p) in enumerate(hg.mech):
            tot = collections.defaultdict(float)
            for src_ in (passg.get((dd, o)), addg.get((dd, o))):
                if src_:
                    for g, pg in src_.items():
                        tot[g] += pg
            if not tot:
                continue
            best = max(tot.items(), key=lambda kv: kv[1])[0]
            Lg[j] = best
            if len(tot) > 1:
                nconf += 1; pconf += sum(v for g, v in tot.items() if g != best)
        self.Lg = Lg
        fr = set(int(x) for x in self.base['Z']['finrows'])
        self.fin_touch = np.array([any(int(x) in fr for x in dd) for (dd, o), p in hg.mech], dtype=bool)
        self.fin_single = np.array([len(dd) > 0 and all(int(x) in fr for x in dd) for (dd, o), p in hg.mech], dtype=bool)
        self.gauge_conflict = (nconf, pconf)

    # ------------------------------------------------------------------ syndromes
    def syndromes(self, pass_dets, det, dpz, dpx, labs):
        """pass_dets: list of fired pass detector ids per shot; det: hand-off detector flips (S, ndet); dpz, dpx:
        D'_Z, D'_X (S, 21) in check order; labs: target crossing labels (S, r-1).  Returns the X and Z syndromes."""
        S = det.shape[0]
        out = {}
        for s in 'XZ':
            nd = self.ndX if s == 'X' else self.ndZ
            syn = np.zeros((S, nd), dtype=np.uint8)
            pid = self.base[s]['pir_ids']
            lookup = {int(x): i for i, x in enumerate(pid) if x >= 0}
            for i, dl in enumerate(pass_dets):
                for x in dl:
                    jj = lookup.get(int(x))
                    if jj is not None:
                        syn[i, jj] = 1
            fr = self.base[s]['finrows']
            syn[:, fr] = dpz if s == 'X' else dpx
            if s == 'X':
                syn[:, self.src_rows.ravel()] = det[:, self.H.i_src]
                syn[:, self.cat_rows] = det[:, self.H.i_cat] ^ labs
            out[s] = syn
        return out

    def decode(self, syn, sector, skip_w=40.0):
        W, Z = self.P.decode_sector(sector, syn, check=0.0, rng=None, skip_w=skip_w)
        zmax = np.maximum(Z[:, 0], Z[:, 1]); zmin = np.minimum(Z[:, 0], Z[:, 1])
        with np.errstate(invalid='ignore', over='ignore'):
            pw = np.exp(zmin - zmax) / (1 + np.exp(zmin - zmax))
        pw = np.where(np.isfinite(pw), pw, 0.5)
        pred = (Z[:, 1] > Z[:, 0]).astype(np.uint8)
        return pred, pw, W, Z
