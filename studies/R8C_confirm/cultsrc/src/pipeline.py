"""Exact-T cultivation sampler: frames + prefilter + exact C(tau) + sector decoder + fidelity.

Per attempt (shot):
  1. frame sampler gives tau (flipped T locations), detector flips f and frame flips of Xbar, Zbar.
  2. tau empty: accepted iff no postselected detector fires; output = ideal T state with the residual Pauli
     (frame flips xor decoder prediction).
  3. tau not empty: prefilter (postselected frame flips must lie in the GF(2) span of the Z-insertion patterns
     of tau and of every later T location), then the exact simulation of C(tau) with Born sampling, early
     rejection on postselected detectors, decoding of D(m_B) xor f, and the logical Bloch vector of the
     C(tau) output with the protocol's record corrections, flipped by the residual Pauli.
  F = (1 + b . b_target) / 2.
"""
import math
import sys
import time

import numpy as np
import stim
from numba import njit

from circuits import build_stream, measurement_info, stream_segments, strip_observables
from frames import FrameSampler
from program import program_from_stream, detector_csr, check_csr
from exactsim import run_program

SQ2 = 1 / math.sqrt(2)


@njit(cache=True)
def extract_columns(packed, shots, nrows):
    """packed: (nrows, nbytes) uint8 detector-major little-endian bits; returns (len(shots), nrows) uint8 0/1."""
    out = np.zeros((shots.shape[0], nrows), dtype=np.uint8)
    for i in range(shots.shape[0]):
        s = shots[i]
        byte = s >> 3
        bit = s & 7
        for r in range(nrows):
            out[i, r] = (packed[r, byte] >> bit) & 1
    return out


@njit(cache=True)
def extract_columns_packed(packed, shots, nrows):
    """Same as extract_columns but returns shot-major little-endian packed rows (len(shots), ceil(nrows/8))."""
    nb = (nrows + 7) // 8
    out = np.zeros((shots.shape[0], nb), dtype=np.uint8)
    for i in range(shots.shape[0]):
        s = shots[i]
        byte = s >> 3
        bit = s & 7
        for r in range(nrows):
            if (packed[r, byte] >> bit) & 1:
                out[i, r >> 3] |= np.uint8(1 << (r & 7))
    return out


@njit(cache=True)
def det_values(rec, det_ptr, det_rec, ndet):
    out = np.zeros(ndet, dtype=np.uint8)
    for d in range(ndet):
        v = 0
        for u in range(det_ptr[d], det_ptr[d + 1]):
            v ^= rec[det_rec[u]]
        out[d] = v
    return out


def _int_from_bits(bits):
    return int.from_bytes(np.packbits(bits.astype(np.uint8), bitorder='little').tobytes(), 'little')


class GF2Basis:
    """Incremental reduced basis of GF(2) vectors stored as Python ints (pivot = lowest set bit)."""

    def __init__(self, vecs=()):
        self.piv = {}
        for v in vecs:
            self.add(v)

    def reduce(self, v):
        while v:
            low = v & -v
            b = self.piv.get(low)
            if b is None:
                return v
            v ^= b
        return 0

    def add(self, v):
        v = self.reduce(v)
        if v:
            low = v & -v
            # keep the basis fully reduced on pivots: eliminate low from existing vectors
            for k in list(self.piv):
                if self.piv[k] & low:
                    self.piv[k] ^= v
            self.piv[low] = v
        return bool(v)

    def copy(self):
        g = GF2Basis()
        g.piv = dict(self.piv)
        return g


class CultExact:
    def __init__(self, kind, d1, noise, p, cult_mode='t_world', KMAX=16, verbose=False):
        t0 = time.time()
        self.kind, self.d1, self.noise, self.p = kind, d1, noise, p
        self.fs = FrameSampler(kind, d1, noise, p, cult_mode=cult_mode)
        fs = self.fs
        L = fs.L
        self.L = L
        self.N = fs.num_dets
        self.n = fs.num_qubits
        # decoder
        if kind == 'e2e':
            from decoder import SectorDecoder
            self.dec = SectorDecoder(fs.info['noisy_gsj'])
            self.ps_mask = self.dec.ps_mask.copy()
        else:
            self.dec = None
            self.ps_mask = np.ones(self.N, dtype=np.bool_)
        self.ps_idx = np.nonzero(self.ps_mask)[0]
        # exact program (noiseless stream, same T numbering)
        stream0, info0 = build_stream(kind, d1, noise, 0)
        assert [(q, s) for (_, q, s, _) in info0['T']] == [(q, s) for (_, q, s, _) in fs.T]
        self.stream0 = stream0
        self.adaptive = fs.adaptive.copy()
        self.fb_index = fs.fb_index.copy()
        # feedback CSR (one record set per d = 5 data qubit) and constants (c0 is fixed below)
        ptr = [0]
        recl = []
        for R in fs.fb_sets:
            recl += list(R)
            ptr.append(len(recl))
        self.fb_ptr = np.array(ptr, dtype=np.int64)
        self.fb_rec = np.array(recl, dtype=np.int64)
        self.fb_c_base = np.array([fs.fb['c'][q] for q in fs.fb['data']], dtype=np.int64)
        self.fb_c0 = 0
        self.fb_c = self.fb_c_base.copy()
        self.n_fb = len(fs.fb_sets)
        self.prog = program_from_stream(stream0, self.n, fb_index_of_loc={int(l): int(self.fb_index[l])
                                                                          for l in np.nonzero(self.adaptive)[0]})
        assert self.prog.nrec == L['nmeas']
        # detectors of the T-world stream (GSJ's detectors, with the d = 5 cat-check detector made T-world, see
        # circuits.t_world_detector_fix); identical to GSJ's for d1 = 3
        recs, obs, dets = measurement_info(fs.full)
        assert len(dets) == self.N
        self.detector_fix = fs.info['detector_fix']
        self.dets = dets
        self.det_ptr, self.det_rec = detector_csr(dets, L['nmeas'])
        self.chk_ptr, self.chk_det = check_csr(dets, self.ps_mask, L['nmeas'])
        self.a_idx = np.array(L['a'], dtype=np.int64)
        self.b_idx = np.array(L['b'], dtype=np.int64)
        # final expectation products: Xbar, Zbar, Ybar = i Xbar Zbar
        pp = list(self.prog.pp_arr) if self.prog.pp else []
        pq = list(self.prog.pq_arr) if self.prog.pq else []
        fo = []
        for terms in ([('X', q) for q in L['xq']], [('Z', q) for q in L['zq']],
                      [('X', q) for q in L['xq']] + [('Z', q) for q in L['zq']]):
            fo.append((len(pp), len(terms)))
            for (pa, q) in terms:
                pp.append({'X': 1, 'Y': 2, 'Z': 3}[pa])
                pq.append(q)
        self.pp_all = np.array(pp, dtype=np.int64)
        self.pq_all = np.array(pq, dtype=np.int64)
        self.final_ops = np.array(fo, dtype=np.int64)
        self.final_ph = np.array([0, 0, 1], dtype=np.int64)
        self.KMAX = KMAX
        self.nT = fs.nT
        self.kmax_seen = 0
        # Z-insertion patterns on postselected detectors, prefilter bases
        self._build_patterns()
        # ideal target (for d1 = 5 also fixes the reference orientation c0 of the classically controlled check)
        self.b_target = None
        good = []
        for c0 in ((0, 1) if self.n_fb else (0,)):
            self.fb_c0 = c0
            self.fb_c = self.fb_c_base ^ c0
            ok = True
            bts = []
            for seed in range(16 if self.n_fb else 8):
                st, rec, b, km = self.run_exact(np.zeros(self.nT, dtype=np.bool_), np.zeros(self.N, dtype=np.int64),
                                                seed)
                if st != 1:
                    ok = False
                    break
                D = det_values(rec, self.det_ptr, self.det_rec, self.N)
                if D.any():
                    ok = False
                    break
                bts.append(b)
            if ok:
                good.append((c0, np.array(bts)))
        assert len(good) == 1, f'ideal circuit rejected for every (or more than one) reference orientation: {[g[0] for g in good]}'
        self.fb_c0, bts = good[0]
        self.fb_c = self.fb_c_base ^ self.fb_c0
        assert np.max(np.abs(bts - bts[0])) < 1e-9, f'ideal output depends on Born outcomes: {bts}'
        self.b_target = bts[0]
        self.setup_seconds = time.time() - t0
        if verbose:
            print(f'[CultExact {kind} d1={d1} {noise} p={p}] setup {self.setup_seconds:.1f}s, b_target={self.b_target}')

    # ------------------------------------------------------------------------------------------
    def _build_patterns(self):
        """Postselected-detector flips of a Z inserted right after each T location, in the T->I circuit."""
        fs = self.fs
        segs = [strip_observables(s) for s in stream_segments(self.stream0)]
        nT = self.nT
        sim = stim.FlipSimulator(batch_size=nT, disable_stabilizer_randomization=True, num_qubits=self.n, seed=0)
        for i, seg in enumerate(segs):
            sim.do(seg)
            if i < len(fs.layers):
                for loc in fs.layers[i]:
                    sim.set_pauli_flip('Z', qubit_index=int(fs.T_qubit[loc]), instance_index=int(loc))
        D = sim.get_detector_flips()  # (N, nT)
        self.Zpat_full = D.T.copy()   # (nT, N) bool
        P = D[self.ps_idx, :].T       # (nT, nps)
        self.Zpat = P
        self.Zpat_int = [_int_from_bits(P[l]) for l in range(nT)]
        nL = len(fs.layers)
        self.layer_of = fs.T_layer
        # union masks and bases of all locations in layers > L
        self.later_basis = []
        self.mask_ge = []
        for L_ in range(nL):
            later = [l for l in range(nT) if self.layer_of[l] > L_]
            self.later_basis.append(GF2Basis([self.Zpat_int[l] for l in later]))
            ge = [l for l in range(nT) if self.layer_of[l] >= L_]
            self.mask_ge.append(P[ge].any(axis=0) if ge else np.zeros(P.shape[1], dtype=np.bool_))

    def prefilter_pass(self, tau_row, fps_bits):
        """tau_row: bool (nT,), fps_bits: bool (nps,) postselected frame flips."""
        locs = np.nonzero(tau_row)[0]
        L0 = int(self.layer_of[locs].min())
        if np.any(fps_bits & ~self.mask_ge[L0]):
            return False
        v = _int_from_bits(fps_bits)
        if v == 0:
            return True
        g = self.later_basis[L0].copy()
        for l in locs:
            if self.layer_of[l] == L0:
                g.add(self.Zpat_int[l])
        return g.reduce(v) == 0

    def run_exact(self, tflip, fdet, seed, forced=None, stop_on_reject=True):
        nrec = self.prog.nrec
        rec = np.zeros(nrec, dtype=np.int64)
        prob = np.zeros(nrec)
        fin = np.zeros(3)
        if forced is None:
            forced = np.full(nrec, -1, dtype=np.int64)
        st, km = run_program(self.n, self.KMAX, self.prog.ops_arr, self.prog.codes_arr, self.pp_all, self.pq_all,
                             tflip.astype(np.bool_), self.chk_ptr, self.chk_det, self.det_ptr, self.det_rec,
                             fdet.astype(np.int64), seed, forced, rec, prob, self.final_ops, self.final_ph, fin,
                             stop_on_reject, self.fb_ptr, self.fb_rec, self.fb_c)
        self.kmax_seen = max(self.kmax_seen, km)
        if st != 1:
            return st, rec, None, km
        sa = int(rec[self.a_idx].sum() & 1) if len(self.a_idx) else 0
        sb = int(rec[self.b_idx].sum() & 1) if len(self.b_idx) else 0
        b = np.array([fin[0] * (-1) ** sa, fin[2] * (-1) ** (sa ^ sb), fin[1] * (-1) ** sb])
        return 1, rec, b, km

    def fidelity(self, b, rX, rZ):
        """b: (..., 3) Bloch vectors (x, y, z); rX, rZ residual flips of Xbar, Zbar."""
        sx = 1 - 2 * rX
        sz = 1 - 2 * rZ
        bt = self.b_target
        return 0.5 * (1 + b[..., 0] * sx * bt[0] + b[..., 1] * sx * sz * bt[1] + b[..., 2] * sz * bt[2])

    # ------------------------------------------------------------------------------------------
    def sample_batch(self, batch, seed, stats=None, diag=False):
        """Returns dict of arrays for accepted shots: gap, F, n_tau, exact; plus counters."""
        fs = self.fs
        sim = stim.FlipSimulator(batch_size=batch, disable_stabilizer_randomization=True,
                                 num_qubits=self.n, seed=seed)
        nbytes = (batch + 7) // 8
        tau_p = np.zeros((self.nT, nbytes), dtype=np.uint8)
        for i, seg in enumerate(fs.segs):
            sim.do(seg)
            if i < len(fs.layers):
                xs = sim.to_numpy(output_xs=True, bit_packed=True)[0]     # (n, nbytes)
                locs = fs.layers[i]
                tau_p[locs] = xs[fs.T_qubit[locs]]
        dets_p = sim.get_detector_flips(bit_packed=True)                  # (N, nbytes)
        obs_p = sim.get_observable_flips(bit_packed=True)                 # (3 or 4, nbytes)
        if batch % 8:
            m = np.uint8((1 << (batch % 8)) - 1)
            tau_p[:, -1] &= m
            dets_p[:, -1] &= m
            obs_p[:, -1] &= m
        # physical T flips (for n_tau) and effective flips relative to the ideal classically controlled circuit:
        # a frame flip of the feedback parity turns every T of the d1 = 5 check around
        tau_phys_p = tau_p.copy()
        if self.n_fb:
            ad = np.nonzero(self.adaptive)[0]
            tau_p[ad] ^= obs_p[3 + self.fb_index[ad]]
        any_ps = np.bitwise_or.reduce(dets_p[self.ps_idx], axis=0)
        tau_any = np.bitwise_or.reduce(tau_p, axis=0)
        acc0_p = ~any_ps & ~tau_any
        acc0 = np.nonzero(np.unpackbits(acc0_p, bitorder='little')[:batch])[0]
        cand = np.nonzero(np.unpackbits(tau_any, bitorder='little')[:batch])[0]
        obs = np.unpackbits(obs_p, axis=1, bitorder='little')[:, :batch]   # (3, batch)
        out_gap, out_F, out_ntau, out_exact, out_fb = [], [], [], [], []
        n_pref_pass = 0
        n_exact_acc = 0
        n_exact_run = 0
        # ---- tau-empty accepted shots
        if len(acc0):
            if self.dec is not None:
                D = extract_columns_packed(dets_p, acc0.astype(np.int64), self.N)
                xh, zh, gx, gz = self.dec.decode_packed(D)
                gap = np.minimum(gx, gz)
            else:
                xh = np.zeros(len(acc0), dtype=bool)
                zh = np.zeros(len(acc0), dtype=bool)
                gap = np.full(len(acc0), np.inf)
            rX = (obs[0, acc0].astype(bool) ^ xh).astype(np.int64)
            rZ = (obs[1, acc0].astype(bool) ^ zh).astype(np.int64)
            F = self.fidelity(np.broadcast_to(self.b_target, (len(acc0), 3)), rX, rZ)
            if diag:
                diag_out = dict(frameX=obs[0, acc0].astype(bool), frameZ=obs[1, acc0].astype(bool),
                                frameY_gsj=obs[2, acc0].astype(bool), xhat=np.asarray(xh, bool),
                                zhat=np.asarray(zh, bool), gap0=gap)
            out_gap.append(gap)
            out_F.append(F)
            out_ntau.append(np.zeros(len(acc0), dtype=np.int64))
            out_exact.append(np.zeros(len(acc0), dtype=bool))
            out_fb.append(np.zeros(len(acc0), dtype=bool))
        # ---- tau shots
        if len(cand):
            taus = extract_columns(tau_p, cand.astype(np.int64), self.nT).astype(bool)
            taus_phys = extract_columns(tau_phys_p, cand.astype(np.int64), self.nT).astype(bool)
            fbf = (obs[3:, cand].any(axis=0) if obs.shape[0] > 3 else np.zeros(len(cand), dtype=bool))
            fps = extract_columns(dets_p[self.ps_idx], cand.astype(np.int64), len(self.ps_idx)).astype(bool)
            # cheap union-mask test, vectorized by first layer
            layer_any = np.stack([taus[:, locs].any(axis=1) for locs in fs.layers])   # (nL, ncand)
            first = np.argmax(layer_any, axis=0)
            keep = np.ones(len(cand), dtype=bool)
            for L0 in np.unique(first):
                sel = first == L0
                keep[sel] = ~np.any(fps[sel] & ~self.mask_ge[L0], axis=1)
            idx = np.nonzero(keep)[0]
            ex_gap, ex_F, ex_ntau, ex_fb = [], [], [], []
            for i in idx:
                if not self.prefilter_pass(taus[i], fps[i]):
                    continue
                n_pref_pass += 1
                s = int(cand[i])
                fdet = extract_columns(dets_p, np.array([s], dtype=np.int64), self.N)[0].astype(np.int64)
                n_exact_run += 1
                st, rec, b, km = self.run_exact(taus[i], fdet, seed=int(seed * 1000003 + s) & 0x7fffffff)
                if st != 1:
                    continue
                D = det_values(rec, self.det_ptr, self.det_rec, self.N) ^ fdet.astype(np.uint8)
                assert not np.any(D[self.ps_idx]), 'early rejection missed a postselected detector'
                if self.dec is not None:
                    xh, zh, gx, gz = self.dec.decode_bool(D[None, :].astype(bool))
                    xh, zh, g = bool(xh[0]), bool(zh[0]), float(min(gx[0], gz[0]))
                else:
                    xh, zh, g = False, False, np.inf
                rX = int(bool(obs[0, s]) ^ xh)
                rZ = int(bool(obs[1, s]) ^ zh)
                F = float(self.fidelity(b, rX, rZ))
                n_exact_acc += 1
                ex_gap.append(g)
                ex_F.append(F)
                ex_ntau.append(int(taus_phys[i].sum()))
                ex_fb.append(bool(fbf[i]))
            if ex_gap:
                out_gap.append(np.array(ex_gap))
                out_F.append(np.array(ex_F))
                out_ntau.append(np.array(ex_ntau, dtype=np.int64))
                out_exact.append(np.ones(len(ex_gap), dtype=bool))
                out_fb.append(np.array(ex_fb, dtype=bool))
        res = dict(
            gap=np.concatenate(out_gap) if out_gap else np.zeros(0),
            F=np.concatenate(out_F) if out_F else np.zeros(0),
            n_tau=np.concatenate(out_ntau) if out_ntau else np.zeros(0, dtype=np.int64),
            exact=np.concatenate(out_exact) if out_exact else np.zeros(0, dtype=bool),
            fbflip=np.concatenate(out_fb) if out_fb else np.zeros(0, dtype=bool),
            n_total=batch, n_tau_shots=len(cand), n_prefilter_pass=n_pref_pass, n_exact_run=n_exact_run,
            n_exact_accepted=n_exact_acc, n_acc0=len(acc0))
        if diag and len(acc0):
            res['diag'] = diag_out
        return res
