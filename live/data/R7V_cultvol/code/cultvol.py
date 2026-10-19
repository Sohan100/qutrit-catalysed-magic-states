"""Exact-T cultivation sampler with per-attempt volume accounting (agent R7V).

CultExactVol subclasses pipeline.CultExact.  Its sample_batch is the parent's code line for line (same frame batch,
same prefilter, same exact runs with the same seeds, same decoder calls, same output arrays in the same order), plus
the stop record of every attempt:

* tau empty: the frame record is exact.  The attempt stops at the last record of its first firing postselected
  detector, or runs to the end.
* tau not empty, prefilter passed: the parent's exact run of C(tau) (early rejection) gives the stop record: the
  last record with a Born probability, or the end when the run completes.
* tau not empty, prefilter rejected (the parent never simulates these):
  the frame theorem puts the postselected detector values of C(tau) in f + span{Zpat(l)}, l over the flipped
  locations of the first flipped layer L0 and over every location of a later layer.  A detector outside the union of
  those supports keeps its frame value f in every branch.  If the first such detector with f = 1 comes no later
  than the first detector inside the union (record order), every Born outcome stops at its record: the stop is
  fixed by the circuit ('proved').  Otherwise we run the exact simulation of C(tau) up to its stop ('simulated'),
  with the parent's seed rule, so the parent's outputs do not change.

Outputs per batch, besides the parent's: hist[c] (stop record histogram, bins 0..nrec-1 and nrec = the end) for the
categories c = 0 tau empty, 1 tau exact (prefilter passed), 2 tau proved, 3 tau simulated, and counters.
"""
import time

import numpy as np
import stim

from pipeline import CultExact, extract_columns, extract_columns_packed, det_values
from exactsim import run_program

CATS = ('tau0', 'exact', 'proved', 'simulated')


class CultExactVol(CultExact):
    def __init__(self, *a, **k):
        super().__init__(*a, **k)
        nps = len(self.ps_idx)
        # last record of every postselected detector (columns in ps_idx order)
        lastrec = np.full(nps, -1, dtype=np.int64)
        for j, d in enumerate(self.ps_idx):
            lastrec[j] = int(self.det_rec[self.det_ptr[d]:self.det_ptr[d + 1]].max())
        self.ps_lastrec = lastrec
        self.ps_order = np.argsort(lastrec, kind='stable')
        self.ps_lastrec_sorted = lastrec[self.ps_order]
        # union of the Z patterns of every location in a layer > L0 (postselected columns)
        nL = len(self.fs.layers)
        P = np.asarray(self.Zpat, dtype=bool)                      # (nT, nps)
        self.later_union = np.zeros((nL, nps), dtype=bool)
        for L0 in range(nL):
            sel = self.layer_of > L0
            if sel.any():
                self.later_union[L0] = P[sel].any(axis=0)
        self.Pf = P.astype(np.float32)
        self.kmax_old = 0          # kmax of the parent's exact runs only
        self.kmax_extra = 0

    # same call as CultExact.run_exact, also returns the probability array (stop record = last positive entry)
    def run_exact_vol(self, tflip, fdet, seed, KMAX=None):
        nrec = self.prog.nrec
        rec = np.zeros(nrec, dtype=np.int64)
        prob = np.zeros(nrec)
        fin = np.zeros(3)
        forced = np.full(nrec, -1, dtype=np.int64)
        st, km = run_program(self.n, self.KMAX if KMAX is None else KMAX, self.prog.ops_arr, self.prog.codes_arr,
                             self.pp_all, self.pq_all, tflip.astype(np.bool_), self.chk_ptr, self.chk_det,
                             self.det_ptr, self.det_rec, fdet.astype(np.int64), seed, forced, rec, prob,
                             self.final_ops, self.final_ph, fin, True, self.fb_ptr, self.fb_rec, self.fb_c)
        if st != 1:
            return st, rec, None, km, prob
        sa = int(rec[self.a_idx].sum() & 1) if len(self.a_idx) else 0
        sb = int(rec[self.b_idx].sum() & 1) if len(self.b_idx) else 0
        b = np.array([fin[0] * (-1) ** sa, fin[2] * (-1) ** (sa ^ sb), fin[1] * (-1) ** sb])
        return 1, rec, b, km, prob

    def _stop_from_run(self, st, rec, prob, fdet):
        """Stop record of an exact run: nrec for a completed run, else the record of the first firing detector."""
        nrec = self.prog.nrec
        if st == 1:
            return nrec, 0
        pos = np.nonzero(prob > 0)[0]
        last = int(pos[-1]) if len(pos) else -1
        if st == 0:
            # check: some postselected detector with last record `last` fires
            fired = False
            for t in range(self.chk_ptr[last], self.chk_ptr[last + 1]):
                d = self.chk_det[t]
                par = int(fdet[d])
                for u in range(self.det_ptr[d], self.det_ptr[d + 1]):
                    par ^= int(rec[self.det_rec[u]])
                fired |= bool(par)
            assert fired, 'exact run stopped at a record with no firing postselected detector'
            return last, 0
        # st == -1: an outcome of probability < 1e-14 was drawn (not seen so far); stop at the next record
        return min(last + 1, nrec - 1), 1

    def frame_first_rec(self, dets_p, batch):
        """First firing postselected record of every shot from the frame record (nrec if none)."""
        nrec = self.prog.nrec
        out = np.full(batch, nrec, dtype=np.int64)
        found = np.zeros(dets_p.shape[1], dtype=np.uint8)
        for j in self.ps_order:
            row = dets_p[self.ps_idx[j]]
            new = row & ~found
            if new.any():
                idx = np.nonzero(np.unpackbits(new, bitorder='little')[:batch])[0]
                out[idx] = self.ps_lastrec[j]
                found |= new
        return out

    # ------------------------------------------------------------------------------------------
    def sample_batch(self, batch, seed, stats=None, diag=False, per_attempt=False):
        """The parent's sample_batch plus volume bookkeeping (see module doc)."""
        fs = self.fs
        nrec = self.prog.nrec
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
        # ---- volume: stop record per attempt and its category
        stop = self.frame_first_rec(dets_p, batch)                       # exact for tau-empty attempts
        cat = np.zeros(batch, dtype=np.int8)
        n_minus1 = 0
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
        n_proved = 0
        n_sim = 0
        n_sim_err = 0
        t_sim = 0.0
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
            pref_ok = np.zeros(len(cand), dtype=bool)
            for i in idx:
                if not self.prefilter_pass(taus[i], fps[i]):
                    continue
                pref_ok[i] = True
                n_pref_pass += 1
                s = int(cand[i])
                fdet = extract_columns(dets_p, np.array([s], dtype=np.int64), self.N)[0].astype(np.int64)
                n_exact_run += 1
                st, rec, b, km, prob = self.run_exact_vol(taus[i], fdet, seed=int(seed * 1000003 + s) & 0x7fffffff)
                self.kmax_seen = max(self.kmax_seen, km)
                self.kmax_old = max(self.kmax_old, km)
                stop[s], e = self._stop_from_run(st, rec, prob, fdet)
                n_minus1 += e
                cat[s] = 1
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
            # ---- prefilter-rejected tau shots: proved stop or exact run to the stop
            rej = np.nonzero(~pref_ok)[0]
            if len(rej):
                tr = taus[rej]
                L0r = first[rej]
                at_L0 = tr & (self.layer_of[None, :] == L0r[:, None])
                mask = (at_L0.astype(np.float32) @ self.Pf) > 0
                mask |= self.later_union[L0r]
                c1 = fps[rej] & ~mask
                ms = mask[:, self.ps_order]
                cs = c1[:, self.ps_order]
                BIG = nrec + 1
                fr = np.where(ms.any(axis=1), self.ps_lastrec_sorted[np.argmax(ms, axis=1)], BIG)
                fc = np.where(cs.any(axis=1), self.ps_lastrec_sorted[np.argmax(cs, axis=1)], BIG)
                proved = (fc < BIG) & (fc <= fr)
                if per_attempt:
                    dbg = dict(rej_shot=cand[rej], fr=fr, fc=fc, L0=L0r, proved=proved, run_t=np.zeros(len(rej)))
                for k in np.nonzero(proved)[0]:
                    s = int(cand[rej[k]])
                    stop[s] = fc[k]
                    cat[s] = 2
                n_proved = int(proved.sum())
                for k in np.nonzero(~proved)[0]:
                    i = rej[k]
                    s = int(cand[i])
                    fdet = extract_columns(dets_p, np.array([s], dtype=np.int64), self.N)[0].astype(np.int64)
                    sd = int(seed * 1000003 + s) & 0x7fffffff
                    t_run = time.time()
                    try:
                        st, rec, b, km, prob = self.run_exact_vol(taus[i], fdet, seed=sd)
                    except Exception:      # register larger than KMAX: same run with a larger register
                        n_sim_err += 1
                        st, rec, b, km, prob = self.run_exact_vol(taus[i], fdet, seed=sd, KMAX=24)
                    self.kmax_extra = max(self.kmax_extra, km)
                    assert st != 1, 'prefilter-rejected attempt completed without rejection'
                    stop[s], e = self._stop_from_run(st, rec, prob, fdet)
                    n_minus1 += e
                    cat[s] = 3
                    n_sim += 1
                    t_sim += time.time() - t_run
                    if per_attempt:
                        dbg['run_t'][k] = time.time() - t_run
        hist = np.zeros((4, nrec + 1), dtype=np.int64)
        np.add.at(hist, (cat.astype(np.int64), stop), 1)
        # accepted attempts are exactly the attempts that run to the end
        n_acc_out = sum(len(g) for g in out_gap)
        assert int(hist[:, nrec].sum()) == n_acc_out, (int(hist[:, nrec].sum()), n_acc_out)
        res = dict(
            gap=np.concatenate(out_gap) if out_gap else np.zeros(0),
            F=np.concatenate(out_F) if out_F else np.zeros(0),
            n_tau=np.concatenate(out_ntau) if out_ntau else np.zeros(0, dtype=np.int64),
            exact=np.concatenate(out_exact) if out_exact else np.zeros(0, dtype=bool),
            fbflip=np.concatenate(out_fb) if out_fb else np.zeros(0, dtype=bool),
            n_total=batch, n_tau_shots=len(cand), n_prefilter_pass=n_pref_pass, n_exact_run=n_exact_run,
            n_exact_accepted=n_exact_acc, n_acc0=len(acc0),
            hist=hist, n_proved=n_proved, n_vol_sim=n_sim, n_vol_sim_bigreg=n_sim_err, n_minus1=n_minus1,
            t_vol_sim=t_sim)
        if per_attempt:
            res['stop'] = stop
            res['cat'] = cat
            if len(cand) and len(rej):
                res['dbg'] = dbg
        if diag and len(acc0):
            res['diag'] = diag_out
        return res
