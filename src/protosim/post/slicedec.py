"""Round-sliced decoder for hypergraph outer codes (set 2, BB [[42,6,6]]): min-weight per observable class (complementary
gap) and the class posterior, from exact per-round coset tables plus a chain over the two-round mechanisms.

Structure.  Every mechanism of the mirror's detector error model touches the detectors of one round ("single-round",
a data error in the interval before that round) or of two consecutive rounds ("two-round": a measurement error, or a
data error between the CX gates of a round, seen by some checks in that round and by the others in the next).  The
global lambda detector and the observable are labels (2 bits).

Single-round mechanisms of round r are summed exactly, for every footprint a (bits of the round's detectors) and label
l, into the tables  S_r(a, l) = sum over subsets with that footprint and label of prod odds  and
M_r(a, l) = min weight  (dynamic programming over the mechanisms, 2^(n_r + 2) entries).  Two-round mechanisms at the
boundary (r, r+1) are enumerated: the candidates of a shot are those that touch a fired detector of round r or r+1,
plus the two-round mechanisms of an exact minimum-weight solution (post/hypergap.py) when it is given, and subsets of
at most k candidates per boundary are taken.  A chain over the rounds then sums (or minimizes) over the subsets,
looking up the single-round tables for what is left in each round.

Exactness.  Every configuration whose two-round part is a subset of the candidates with at most k per boundary is
counted exactly once, with all single-round configurations (logical completions and their multiplicities included).
Left out: configurations that use a two-round mechanism touching no fired detector (mostly vacuum loops, which affect
both classes alike), or more than k per boundary.

    sd = SliceDecoder(hypergap, det_round)          # det_round[row] = round index (-1 for lambda)
    out = sd.decode(synd_rows, x0_list=None)        # synd_rows: (shots, nd) uint8 over hypergap rows
    out['w'] (shots, 2) min weights, out['logZ'] (shots, 2) log class sums, out['gap_db'], out['pw']
"""
import itertools
import math

import numpy as np

INF = 1e300
SH = 24          # bit shift of the second pending round (rounds have at most 24 detectors)
MASK = (1 << SH) - 1


class SliceDecoder:
    def __init__(self, hg, det_round, k=3, cache_path=None, verbose=True, prune=45.0, cmax=24, force_x0=False):
        self.hg = hg
        self.k = k
        self.force_x0 = force_x0
        self.prune = prune
        self.cmax = cmax
        self.half = 0.5
        self.g_max = 35.0
        self.lib_of = None
        det_round = np.asarray(det_round, dtype=np.int64)
        lam = hg.lam_row
        self.lam = lam
        rounds = sorted(set(int(r) for r in det_round if r >= 0))
        assert rounds == list(range(len(rounds))), rounds
        self.R = R = len(rounds)
        self.rows_of = [np.flatnonzero(det_round == r) for r in range(R)]
        self.nbits = [len(x) for x in self.rows_of]
        self.bit_of = {}
        for r in range(R):
            for b, row in enumerate(self.rows_of[r]):
                self.bit_of[int(row)] = (r, b)
        self.nlab = 2 if lam is None else 4          # label = 2*o + lam
        single = [[] for _ in range(R)]
        two = [[] for _ in range(max(R - 1, 1))]
        self.mech_info = []
        for j, ((dd, o), p) in enumerate(hg.mech):
            l = 0
            regs = []
            for x in dd:
                if lam is not None and x == lam:
                    l ^= 1
                else:
                    regs.append(int(x))
            lab = (2 * int(o) + l) if lam is not None else int(o)
            rs = sorted(set(self.bit_of[x][0] for x in regs))
            fp = {}
            for x in regs:
                r, b = self.bit_of[x]
                fp[r] = fp.get(r, 0) ^ (1 << b)
            if len(rs) == 0:
                single[0].append((j, 0, lab))
                self.mech_info.append(('s', 0, 0, 0, lab))
            elif len(rs) == 1:
                single[rs[0]].append((j, fp[rs[0]], lab))
                self.mech_info.append(('s', rs[0], fp[rs[0]], 0, lab))
            elif len(rs) in (2, 3) and rs[-1] - rs[0] <= 2:
                r0 = rs[0]
                a, b = fp[r0], fp.get(r0 + 1, 0)
                c3 = fp.get(r0 + 2, 0)
                two[r0].append((j, a, b, lab))
                self.mech_info.append(('t', r0, a, b | (c3 << SH), lab))
            else:
                raise ValueError('mechanism %d spans rounds %s' % (j, rs))
        self.single = single
        self.two = two
        self.w = hg.w
        self.lo = np.log(hg.p / (1 - hg.p))          # log odds = -w
        # label variants: two-round mechanisms with the same detector parts
        self.variants = {}
        for r in range(len(two)):
            for (j, a, b, lab) in two[r]:
                self.variants.setdefault((r, a, self.mech_info[j][3]), []).append(j)
        # two-round mechanisms indexed by the detectors they touch
        self.two_touch = {}
        for r in range(len(two)):
            for (j, a, b, lab) in two[r]:
                bc = self.mech_info[j][3]
                for bit in range(self.nbits[r]):
                    if a >> bit & 1:
                        self.two_touch.setdefault((r, bit), []).append(j)
                for bit in range(self.nbits[r + 1]):
                    if b >> bit & 1:
                        self.two_touch.setdefault((r + 1, bit), []).append(j)
                if r + 2 < R:
                    for bit in range(self.nbits[r + 2]):
                        if (bc >> SH) >> bit & 1:
                            self.two_touch.setdefault((r + 2, bit), []).append(j)
        self.tables(cache_path, verbose)

    # ------------------------------------------------------------------ tables
    def tables(self, cache_path=None, verbose=True):
        import os
        import time
        self.S = []
        self.M = []
        for r in range(self.R):
            n = self.nbits[r]
            size = (1 << n) * self.nlab
            fn = None if cache_path is None else '%s.r%d.npz' % (cache_path, r)
            if fn and os.path.exists(fn):
                z = np.load(fn)
                self.S.append(z['S'])
                self.M.append(z['M'])
                continue
            t0 = time.time()
            S = np.zeros(size)
            M = np.full(size, np.float32(1e30), dtype=np.float32)
            S[0] = 1.0
            M[0] = 0.0
            ar = np.arange(size, dtype=np.int64)
            for (j, fpv, lab) in self.single[r]:
                idx = (fpv * self.nlab) | lab
                perm = ar ^ idx
                odds = math.exp(self.lo[j])
                S = S + odds * S[perm]
                np.minimum(M, M[perm] + np.float32(self.w[j]), out=M)
            self.S.append(S)
            self.M.append(M)
            if fn:
                np.savez(fn, S=S, M=M)
            if verbose:
                print('  slice table round %d: %d bits, %d single-round mechanisms, %.1fs' % (
                    r, n, len(self.single[r]), time.time() - t0), flush=True)

    # ------------------------------------------------------------------ per shot
    def _subsets(self, r, cands, forced=(), units=()):
        """subsets of the candidate two-round mechanisms of boundary r: every subset with at most k elements, and
        (forced given) every subset of the forced mechanisms combined with at most k other candidates:
        arrays A, B, lab, logodds."""
        forced = [j for j in forced if j in cands]
        others = [j for j in cands if j not in forced]
        if forced:
            base = []
            nf = len(forced)
            n_oc = sum(math.comb(len(others), kk) for kk in range(0, min(self.k, len(others)) + 1))
            if nf <= 14 and (2 ** nf) * n_oc <= 2000000:
                sizes = range(0, nf + 1)
            else:
                # memory guard: very large forced sets keep the subsets near empty or near full
                sizes = sorted(set(list(range(0, 3)) + list(range(nf - 2, nf + 1))))
                self.n_forced_guard = getattr(self, 'n_forced_guard', 0) + 1
            for kf in sizes:
                for fc in itertools.combinations(forced, kf):
                    base.append(fc)
            combos = set()
            for fc in base:
                for kk in range(0, min(self.k, len(others)) + 1):
                    for oc in itertools.combinations(others, kk):
                        combos.add(tuple(sorted(fc + oc)))
                for u in units:
                    # library units: symmetric difference with the forced part (a mechanism used twice cancels)
                    combos.add(tuple(sorted(set(fc) ^ set(u))))
            info = {j: (self.mech_info[j][2], self.mech_info[j][3], self.mech_info[j][4], self.lo[j])
                    for j in set(cands) | set(j for u in units for j in u)}
            combos = sorted(combos, key=lambda t: (len(t), t))
            A, B, L, LO = [], [], [], []
            for comb in combos:
                a = b = l = 0
                lo = 0.0
                for j in comb:
                    a ^= info[j][0]; b ^= info[j][1]; l ^= info[j][2]; lo += info[j][3]
                A.append(a); B.append(b); L.append(l); LO.append(lo)
            return (np.array(A, dtype=np.int64), np.array(B, dtype=np.int64), np.array(L, dtype=np.int64),
                    np.array(LO))
        if units:
            return self._subsets(r, cands, forced=[], units=units) if False else self._subsets_units(r, cands, units)
        info = [(self.mech_info[j][2], self.mech_info[j][3], self.mech_info[j][4], self.lo[j]) for j in cands]
        A, B, L, LO, NS = [0], [0], [0], [0.0], [0]
        n = len(info)
        for kk in range(1, min(self.k, n) + 1):
            for comb in itertools.combinations(range(n), kk):
                a = b = l = 0
                lo = 0.0
                for i in comb:
                    a ^= info[i][0]
                    b ^= info[i][1]
                    l ^= info[i][2]
                    lo += info[i][3]
                A.append(a)
                B.append(b)
                L.append(l)
                LO.append(lo)
                NS.append(kk)
        return (np.array(A, dtype=np.int64), np.array(B, dtype=np.int64), np.array(L, dtype=np.int64),
                np.array(LO))

    def _subsets_units(self, r, cands, units):
        combos = set([()])
        cands = list(cands)
        for kk in range(1, min(self.k, len(cands)) + 1):
            for oc in itertools.combinations(cands, kk):
                combos.add(tuple(sorted(oc)))
        for u in units:
            combos.add(tuple(sorted(u)))
        combos = sorted(combos, key=lambda t: (len(t), t))
        A, B, L, LO = [], [], [], []
        for comb in combos:
            a = b = l = 0
            lo = 0.0
            for j in comb:
                a ^= self.mech_info[j][2]; b ^= self.mech_info[j][3]; l ^= self.mech_info[j][4]; lo += self.lo[j]
            A.append(a); B.append(b); L.append(l); LO.append(lo)
        return (np.array(A, dtype=np.int64), np.array(B, dtype=np.int64), np.array(L, dtype=np.int64), np.array(LO))

    def decode_one(self, srow, x0=None, extra=(), extra_units=()):
        """srow: syndrome over hypergap rows (uint8). Returns (w[2], logZ[2]) for observable classes 0, 1.
        extra: mechanisms forced like x0 (every subset is tried). extra_units: a full solution (e.g. a wrong-class
        seed) whose multi-round mechanisms enter per boundary as one unit, combined with the forced subsets."""
        nlab = self.nlab
        lam_obs = int(srow[self.lam]) if self.lam is not None else 0
        D = []
        for r in range(self.R):
            v = 0
            for b, row in enumerate(self.rows_of[r]):
                if srow[row]:
                    v |= 1 << b
            D.append(v)
        # candidates per boundary: two-round mechanisms with at least half of their detectors fired, the two-round
        # mechanisms of the given exact solution x0 and their label variants (same detectors, other labels)
        cands = [set() for _ in range(len(self.two))]
        seen = set()
        for r in range(self.R):
            for b, row in enumerate(self.rows_of[r]):
                if srow[row]:
                    for j in self.two_touch.get((r, b), ()):
                        if j in seen:
                            continue
                        seen.add(j)
                        _, rr, a, bb, _ = self.mech_info[j]
                        b2, c2 = bb & MASK, bb >> SH
                        nf = bin(a & D[rr]).count('1') + bin(b2 & D[rr + 1]).count('1')
                        tot = bin(a).count('1') + bin(b2).count('1') + bin(c2).count('1')
                        if c2:
                            nf += bin(c2 & D[rr + 2]).count('1')
                        if nf >= self.half * tot:
                            cands[rr].add(j)
        if getattr(self, 'meas_all', None) is not None:
            # refinement mode: every measurement-error mechanism (one check, two consecutive rounds) of the chosen
            # boundaries is a candidate, whether or not its detectors fired
            if not hasattr(self, '_meas_of'):
                self._meas_of = [[j for (j, a, b, lab) in self.two[r] if a == b and a and (a & (a - 1)) == 0
                                  and (self.mech_info[j][3] >> SH) == 0] for r in range(len(self.two))]
            for r in (range(len(self.two)) if self.meas_all == 'all' else self.meas_all):
                cands[r] |= set(self._meas_of[r])
        forced = [set() for _ in range(len(self.two))]
        fv = getattr(self, 'force_variants', True)
        for j in list(x0 if x0 is not None else ()) + list(extra):
            if self.mech_info[j][0] == 't':
                for jj in (self.variants.get(self.mech_info[j][1:4], (j,)) if fv else (j,)):
                    forced[self.mech_info[jj][1]].add(jj)
        for r in range(len(self.two)):
            c = cands[r] - forced[r]
            room = max(0, self.cmax - len(forced[r]))
            if len(c) > room:
                # keep the lightest (the cap is a safety valve for very noisy shots, which are rejected anyway)
                c = set(sorted(c, key=lambda j: self.w[j])[:room])
                self.n_capped = getattr(self, 'n_capped', 0) + 1
            cands[r] = c | forced[r]
        units = [set() for _ in range(len(self.two))]
        if len(extra_units):
            byb = {}
            for j in extra_units:
                j = int(j)
                if self.mech_info[j][0] == 't':
                    byb.setdefault(self.mech_info[j][1], []).append(j)
            for r_, js in byb.items():
                units[r_].add(tuple(sorted(js)))
        if getattr(self, 'lib_of', None) is not None:
            touch = set()
            for r in range(len(self.two)):
                touch |= cands[r]
            for rr in range(self.R):
                for b, row in enumerate(self.rows_of[rr]):
                    if srow[row]:
                        touch |= set(self.two_touch.get((rr, b), ()))
            x0set = set(int(j) for j in (x0 if x0 is not None else ()))
            for m in touch | x0set:
                for e in self.lib_of.get(m, ()):
                    Y, f = self.lib[e]
                    rel = f - 2.0 * sum(self.w[j] for j in Y if j in x0set)
                    if rel <= self.g_max:
                        for j in Y:
                            pass
                        byb = {}
                        for j in Y:
                            byb.setdefault(self.mech_info[j][1], []).append(j)
                        for r_, js in byb.items():
                            units[r_].add(tuple(sorted(js)))
        if getattr(self, 'all_cands', False):
            # validation mode: every multi-round mechanism of every boundary is a candidate (no cap)
            cands = [set(j for (j, _, _, _) in self.two[r]) for r in range(len(self.two))]
        # chain: states (Bpend, lab) -> (min weight, log sum)
        st_b = np.zeros(1, dtype=np.int64)
        st_l = np.zeros(1, dtype=np.int64)
        st_w = np.zeros(1)
        st_z = np.zeros(1)
        for r in range(self.R):
            if r < len(self.two) and self.R > 1:
                A, B, L, LO = self._subsets(r, sorted(cands[r]), sorted(forced[r]) if self.force_x0 else (),
                                            units=sorted(units[r]))
            else:
                A = np.zeros(1, dtype=np.int64); B = A.copy(); L = A.copy(); LO = np.zeros(1)
            # pairs (state i, subset s), in chunks
            ni, ns = len(st_b), len(A)
            pair_cap = getattr(self, 'pair_cap', 20000000)
            if ni * ns > pair_cap and ns > 1:
                # memory guard: keep the subsets with the fewest mechanisms (all of size <= 1 first), up to the cap
                self.n_pair_cap = getattr(self, 'n_pair_cap', 0) + 1
                nkeep = max(1, pair_cap // max(ni, 1))
                A, B, L, LO = A[:nkeep], B[:nkeep], L[:nkeep], LO[:nkeep]
                ns = len(A)
            keys_b, keys_l, vals_w, vals_z = [], [], [], []
            step = max(1, 2000000 // ns)
            for c0 in range(0, ni, step):
                c1 = min(ni, c0 + step)
                ii = np.repeat(np.arange(c0, c1), ns)
                ss = np.tile(np.arange(ns), c1 - c0)
                foot = D[r] ^ (st_b[ii] & MASK) ^ A[ss]
                base = foot * nlab
                lab0 = st_l[ii] ^ L[ss]
                wsum = st_w[ii] - LO[ss]
                zsum = st_z[ii] + LO[ss]
                newB = (st_b[ii] >> SH) ^ B[ss]
                for tl in range(nlab):
                    m = self.M[r][base | tl].astype(np.float64)
                    s = self.S[r][base | tl]
                    ok = s > 0
                    keys_b.append(newB[ok])
                    keys_l.append((lab0 ^ tl)[ok])
                    vals_w.append((wsum + m)[ok])
                    vals_z.append(zsum[ok] + np.log(s[ok]))
            kb = np.concatenate(keys_b)
            kl = np.concatenate(keys_l)
            vw = np.concatenate(vals_w)
            vz = np.concatenate(vals_z)
            if len(kb) == 0:
                return np.array([INF, INF]), np.array([-INF, -INF])
            key = kb * nlab + kl
            uk, inv = np.unique(key, return_inverse=True)
            nw = np.full(len(uk), INF)
            np.minimum.at(nw, inv, vw)
            mz = np.full(len(uk), -INF)
            np.maximum.at(mz, inv, vz)
            nz = np.zeros(len(uk))
            np.add.at(nz, inv, np.exp(vz - mz[inv]))
            nz = mz + np.log(nz)
            # prune: states far above the best (min weight) and far below the largest sum cannot matter
            keep = (nw <= nw.min() + self.prune) | (nz >= nz.max() - self.prune)
            cap = getattr(self, 'state_cap', 20000)
            if keep.sum() > cap:
                # memory guard for very noisy shots: the lightest states and the largest sums, cap/2 of each
                self.n_state_cap = getattr(self, 'n_state_cap', 0) + 1
                h = cap // 2
                iw = np.argsort(nw, kind='stable')[:h]
                iz = np.argsort(-nz, kind='stable')[:h]
                keep = np.zeros(len(nw), dtype=bool)
                keep[iw] = True
                keep[iz] = True
            st_b = (uk // nlab)[keep]
            st_l = (uk % nlab)[keep]
            st_w = nw[keep]
            st_z = nz[keep]
            if getattr(self, '_hook', None) is not None:
                self._hook(st_w, st_l)
        # final: pending must be 0 (no boundary after the last round)
        out_w = np.full(2, INF)
        out_z = np.full(2, -INF)
        for i in range(len(st_b)):
            if st_b[i] != 0:
                continue
            lab = int(st_l[i])
            if self.lam is not None:
                o, l = lab >> 1, lab & 1
                if l != lam_obs:
                    continue
            else:
                o = lab
            out_w[o] = min(out_w[o], st_w[i])
            out_z[o] = np.logaddexp(out_z[o], st_z[i])
        return out_w, out_z

    def build_library(self, f_max=40.0, verbose=True):
        """Library of local logical loops: for every single multi-round mechanism and every pair of multi-round
        mechanisms Y, f(Y) = w(Y) + the lightest single-round completion (tables M_r of each round) to a loop with
        labels o = 1, lambda = 0.  Entries with f(Y) <= f_max are kept and indexed by mechanism; decode_one adds the
        multi-round sets Y of the entries that touch the shot (its fired detectors or x0) as extra subset units."""
        import time
        t0 = time.time()
        nlab = self.nlab
        ms = [j for r in range(len(self.two)) for (j, _, _, _) in self.two[r]]
        ms = np.array(ms, dtype=np.int64)
        R = self.R
        # per mechanism: footprint per round (rounds r0, r0+1, r0+2), label, weight
        fp = np.zeros((len(ms), R), dtype=np.int64)
        lab = np.zeros(len(ms), dtype=np.int64)
        for i, j in enumerate(ms):
            _, r0, a, bc, l = self.mech_info[j]
            fp[i, r0] ^= a
            if r0 + 1 < R:
                fp[i, r0 + 1] ^= bc & MASK
            if r0 + 2 < R:
                fp[i, r0 + 2] ^= bc >> SH
            lab[i] = l
        wv = self.w[ms]
        target = 2 if self.lam is not None else 1          # o = 1, lambda = 0
        Mf = [m.astype(np.float64) for m in self.M]

        def cost(F, L, Wt):
            # F: (n, R) footprints, L: (n,) labels, Wt: (n,) weights -> (n,) loop costs
            n = F.shape[0]
            acc = np.full((n, nlab), np.inf)
            acc[:, 0] = 0.0
            for r in range(R):
                v = np.stack([Mf[r][F[:, r] * nlab + l] for l in range(nlab)], axis=1)
                new = np.full((n, nlab), np.inf)
                for a in range(nlab):
                    for b in range(nlab):
                        np.minimum(new[:, a ^ b], acc[:, a] + v[:, b], out=new[:, a ^ b])
                acc = new
            tl = target ^ L
            return Wt + acc[np.arange(n), tl]
        lib = []
        c1 = cost(fp, lab, wv)
        for i in np.flatnonzero(c1 <= f_max):
            lib.append(((int(ms[i]),), float(c1[i])))
        n = len(ms)
        for i in range(n - 1):
            F = fp[i] ^ fp[i + 1:]
            L = lab[i] ^ lab[i + 1:]
            Wt = wv[i] + wv[i + 1:]
            c2 = cost(F, L, Wt)
            for jj in np.flatnonzero(c2 <= f_max):
                lib.append(((int(ms[i]), int(ms[i + 1 + jj])), float(c2[jj])))
        self.lib = lib
        self.lib_of = {}
        for e, (Y, f) in enumerate(lib):
            for m in Y:
                self.lib_of.setdefault(m, []).append(e)
        empty = cost(np.zeros((1, R), dtype=np.int64), np.zeros(1, dtype=np.int64), np.zeros(1))[0]
        if verbose:
            print('  library: %d multi-round mechanisms, %d entries with f <= %.1f (empty-set loop %.2f), %.0fs' % (
                n, len(lib), f_max, empty, time.time() - t0), flush=True)
        return lib

    def decode(self, synd, x0_list=None):
        synd = np.asarray(synd, dtype=np.uint8)
        S = synd.shape[0]
        W = np.zeros((S, 2))
        Z = np.zeros((S, 2))
        cache = {}
        for i in range(S):
            key = synd[i].tobytes()
            x0 = None if x0_list is None else x0_list[i]
            if x0 is None and key in cache:
                W[i], Z[i] = cache[key]
                continue
            w, z = self.decode_one(synd[i], x0)
            W[i], Z[i] = w, z
            if x0 is None:
                cache[key] = (w, z)
        lo = np.minimum(W[:, 0], W[:, 1])
        hi = np.maximum(W[:, 0], W[:, 1])
        gap = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10 / math.log(10)))
        zmax = np.maximum(Z[:, 0], Z[:, 1])
        pw = np.exp(np.minimum(Z[:, 0], Z[:, 1]) - zmax) / (1 + np.exp(np.minimum(Z[:, 0], Z[:, 1]) - zmax))
        # maximum-posterior class (the min-weight class differs only in shots with a tiny gap)
        pred = (Z[:, 1] > Z[:, 0]).astype(np.uint8)
        pred_w = (W[:, 1] < W[:, 0]).astype(np.uint8)
        return dict(w=W, logZ=Z, gap_db=gap, pw=pw, pred=pred, pred_w=pred_w)
