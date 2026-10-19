"""Steane catalyst posterior v5 (agent R3P_posterior, 2026-10-09).  Extends R2J's steanepost2 (v4) without changing
its likelihood or hypothesis enumeration; v5 changes the fatal model and adds hypotheses:

  1. Joint span test.  v4 marked each process fatal on its own (alive at the shift, or covering every gate-1 or gate-2
     CC layer of its qutrit) and combined processes as independent.  A shot fails with F = 1/2 whenever the parities
     revealed by all its catalyst errors multiply to the full column parity (Zbar).  Two late processes on different
     qutrits, or an X-sector and a Z-sector process, can do this together while each alone is harmless.  v5 computes,
     for every hypothesis of both sectors, the GF(2) span of the revealed segment parities of all its processes and
     counts it fatal (F = 1/2) when the span holds the all-ones vector; alive at the shift stays fatal (v4 rule).
  2. Silent transients (two faults inside one window between consecutive slots of a sector, no slot sees them)
     reveal the parity of the CC layers they cross.  Their prior R(u) completes the span of a hypothesis.
  3. Three overlapping processes per sector (v4: a third only if disjoint in time from a top pair), from exact slot
     likelihood tables of three active qutrits.

est_cat5 = 0.5 p_span + 1.0 p_shift + 0.5 p_sil.
"""
import math, os, sys, itertools
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from steanepost2 import SteanePost  # noqa: E402  (agent copy of R2J's v4)


def canon(vecs):
    """canonical reduced basis (sorted tuple) of the GF(2) span of int vectors"""
    basis = []
    for v in vecs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis = [min(b, b ^ v) for b in basis] + [v]
    return tuple(sorted(basis))


def in_span(basis, x):
    for b in sorted(basis, reverse=True):
        x = min(x, x ^ b)
    return x == 0


def span_elems(basis):
    out = [0]
    for b in basis:
        out += [x ^ b for x in out]
    return out


class SteanePost5(SteanePost):
    def __init__(self, *a, triples=True, top5=1e-8, **k):
        super().__init__(*a, **k)
        TL = self.TL
        self.bit_of_cc = {idx: r for idx, tk, r, q, t in TL.cc}
        self.w = 1 + max(self.bit_of_cc.values())
        self.ONES = (1 << self.w) - 1
        self.top5 = top5
        self.triples = triples
        self._spans()
        self._silent()
        self.comb_cache = {}
        self.pc_cache = {}
        self.mg_cache = {}
        self.fat_cache = {}
        if triples:
            self._tables3()

    # ---------------------------------------------------------------- per-process (shift flag, span) distributions
    def _spans(self):
        TL = self.TL
        self.pd = {}
        for s in 'XZ':
            dt = TL.det[s]
            K = len(dt)
            A, B = self.ab[s]
            pd = {}
            for j in range(self.n):
                E = TL.ev.get(j)
                if E is None:
                    continue
                pr = (2 * E[:, 1] + 4 * E[:, 3]) if s == 'Z' else (2 * E[:, 2] + 4 * E[:, 3])
                tau = E[:, 0]
                cc = TL.cc_by_t.get(j, [])
                cct = [tk for tk, _ in cc]
                parts = {}
                for c in range(K):
                    lo = dt[c - 1] if c > 0 else -1e9
                    hi = dt[c]
                    m = (tau > lo) & (tau < hi)
                    tot = pr[m].sum()
                    if tot <= 0:
                        continue
                    bnd = sorted(set([lo] + [x for x in cct if lo < x < hi] + [hi]))
                    pl = []
                    for x0, x1 in zip(bnd[:-1], bnd[1:]):
                        w = pr[m & (tau > x0) & (tau < x1)].sum()
                        if w > 0:
                            pl.append((w / tot, 0.5 * (x0 + x1) if x0 > -1e8 else x1 - 0.5))
                    parts[c] = pl
                for q, (a, b) in enumerate(zip(A, B)):
                    a = int(a); b = int(b)
                    if a not in parts or (b < K and b not in parts):
                        continue
                    rem = parts[b] if b < K else [(1.0, 1e18)]
                    acc = defaultdict(float)
                    for w1, t1 in parts[a]:
                        for w2, t2 in rem:
                            # alive at the shift with a branch-dependent sign: a Z-type error (sector X) that crossed a
                            # gate-1 CC of its qutrit before the shift picks up a branch-dependent phase
                            shift = (s == 'X') and (t1 < TL.shift < t2) and any(t1 < tk < TL.shift for tk in cct)
                            bounds = [t1] + list(dt[a:b]) + ([t2] if b < K else [])
                            V = []
                            for x0, x1 in zip(bounds[:-1], bounds[1:]):
                                u = 0
                                for tk, idx in cc:
                                    if x0 < tk < x1:
                                        u ^= 1 << self.bit_of_cc[idx]
                                if u:
                                    V.append(u)
                            acc[(shift, canon(V))] += w1 * w2
                    pd[(j, q)] = [(w, sh, sp) for (sh, sp), w in acc.items()]
            self.pd[s] = pd

    def _silent(self):
        """R[u]: probability per shot of a silent transient (no slot of its sector sees it) revealing parity u."""
        TL = self.TL
        R = defaultdict(float)
        for j in range(self.n):
            E = TL.ev.get(j)
            if E is None:
                continue
            cc = TL.cc_by_t.get(j, [])
            for cls, col, nf, secs in (('XO', 1, 2, ('Z',)), ('ZO', 2, 2, ('X',)), ('MX', 3, 4, ('Z', 'X'))):
                ticks = sorted(set(t for s in secs for t in TL.det[s]))
                bounds = [-1e9] + ticks + [1e9]
                cct = [tk for tk, _ in cc]
                for lo, hi in zip(bounds[:-1], bounds[1:]):
                    m = (E[:, 0] > lo) & (E[:, 0] < hi) & (E[:, col] > 0)
                    if m.sum() < 2:
                        continue
                    a = E[m]
                    inside = [(tk, idx) for tk, idx in cc if lo < tk < hi]
                    if not inside:
                        continue
                    cuts = [lo] + [tk for tk, _ in inside] + [hi]
                    # sub-intervals between the CC ticks of this qutrit inside the window
                    A1 = np.zeros(len(cuts) - 1); B2 = np.zeros(len(cuts) - 1)
                    for x in a:
                        kk = int(np.searchsorted(cuts, x[0]) - 1)
                        A1[kk] += nf * x[col]
                        B2[kk] += 2 * x[col]
                    for i1 in range(len(A1)):
                        if A1[i1] <= 0:
                            continue
                        u = 0
                        for i2 in range(i1 + 1, len(B2)):
                            u ^= 1 << self.bit_of_cc[inside[i2 - 1][1]]
                            if B2[i2] > 0 and u:
                                R[u] += A1[i1] * B2[i2] * 0.5
        self.R = dict(R)
        R2 = defaultdict(float)
        it = list(self.R.items())
        for i, (u1, r1) in enumerate(it):
            R2[0] += 0.5 * r1 * r1
            for u2, r2 in it[i + 1:]:
                R2[u1 ^ u2] += r1 * r2
        self.R2 = dict(R2)
        self.R_tot = sum(self.R.values())

    def p_complete(self, basis):
        c = self.pc_cache.get(basis)
        if c is None:
            c = 0.0
            for v in span_elems(basis):
                x = self.ONES ^ v
                c += self.R.get(x, 0.0) + self.R2.get(x, 0.0)
            self.pc_cache[basis] = c
        return c

    def merge(self, b1, b2):
        if not b1:
            return b2
        if not b2:
            return b1
        key = (b1, b2)
        r = self.mg_cache.get(key)
        if r is None:
            r = canon(list(b1) + list(b2))
            if len(self.mg_cache) > 500000:
                self.mg_cache = {}
            self.mg_cache[key] = r
        return r

    # ---------------------------------------------------------------- three active qutrits: slot likelihoods
    def _tables3(self):
        n = self.n
        self.Psets3 = list(itertools.combinations(range(n), 3))
        self.P3idx = {P: i for i, P in enumerate(self.Psets3)}
        self.coef3 = {}
        for s in 'XZ':
            H = self.SL.H[s]
            r = H.shape[0]
            Rs = [(np.zeros(r, dtype=np.int64), 0)]
            for j in range(n):
                for b in (1, 2):
                    Rs.append(((b * H[:, j]) % 3, 1))
            Rv = np.array([x for x, _ in Rs])
            Rw = np.array([w for _, w in Rs])
            pw = (1 << np.arange(r))
            C = np.zeros((2, len(self.Psets3), 1 << r))
            amps = list(itertools.product((1, 2), repeat=3))
            for pi, P in enumerate(self.Psets3):
                for Am in amps:
                    v = np.zeros(r, dtype=np.int64)
                    for j, a in zip(P, Am):
                        v = (v + a * H[:, j]) % 3
                    codes = ((((v[None, :] + Rv) % 3) != 0).astype(np.int64) * pw).sum(axis=1)
                    for w in range(2):
                        sel = Rw == w
                        C[w, pi] += np.bincount(codes[sel], minlength=1 << r) / len(amps)
            self.coef3[s] = C

    def set_mu(self, mu):
        super().set_mu(mu)
        if self.triples:
            self.LL3 = {}
            for s in 'XZ':
                C = self.coef3[s]
                m = self.mu[s] / 2.0
                L = C[0][:, None, :] + C[1][:, None, :] * m[None, :, None]
                self.LL3[s] = np.log(np.maximum(L, 1e-300))

    def _ll_set(self, s, act, k, code):
        """log-likelihood of slot k of sector s with the set act of active qutrits (size 0..3)"""
        act = tuple(sorted(act))
        if len(act) <= 2:
            return self.LL[s][self.Pidx[act], k, code]
        return self.LL3[s][self.P3idx[act], k, code]


    # ---------------------------------------------------------------- faster copy of J's sector_post (no pf, pruned)
    def sector_post5(self, s, codes, M=24, top=1e-8):
        LL = self.LL[s]
        K = self.K[s]
        n = self.n
        ks = np.arange(K)
        LE = LL[0, ks, codes]
        L1 = LL[1:1 + n][:, ks, codes]
        D1 = L1 - LE[None, :]
        P1 = np.concatenate([np.zeros((n, 1)), np.cumsum(D1, axis=1)], axis=1)
        A, B = self.ab[s]
        S1 = P1[:, B] - P1[:, A] + self.lprior[s]
        base = LE.sum()
        flat = S1.ravel()
        M = min(M, flat.size)
        topi = np.argpartition(-flat, M - 1)[:M]
        topi = topi[np.argsort(-flat[topi])]
        js = topi // S1.shape[1]
        qs = topi % S1.shape[1]
        best = flat[topi[0]]
        cut = best + math.log(top) - 2.0
        pr_ll, pr_h = [], []
        L2cache = {}
        Aq = A[qs]; Bq = B[qs]; fq = flat[topi]
        for u in range(M):
            if fq[u] + fq[min(u + 1, M - 1)] < cut - 30:
                break
            j1 = int(js[u]); a1 = int(Aq[u]); b1 = int(Bq[u])
            for v in range(u + 1, M):
                j2 = int(js[v])
                if j1 == j2:
                    continue
                a2 = int(Aq[v]); b2 = int(Bq[v])
                lo, hi = max(a1, a2), min(b1, b2)
                ov = 0.0
                if lo < hi:
                    key = (min(j1, j2), max(j1, j2))
                    Q = L2cache.get(key)
                    if Q is None:
                        L2 = LL[self.Pidx[key], ks, codes]
                        Q = np.concatenate([[0.0], np.cumsum(L2 - LE - D1[j1] - D1[j2])])
                        L2cache[key] = Q
                    ov = Q[hi] - Q[lo]
                pr_ll.append(fq[u] + fq[v] + ov)
                pr_h.append(((j1, int(qs[u])), (j2, int(qs[v]))))
        disj = self.disj.get(s)
        if disj is None:
            disj = self.disj[s] = np.argwhere(B[:, None] <= A[None, :])
        seen_j = []
        for u in range(M):
            j = int(js[u])
            if j in seen_j:
                continue
            seen_j.append(j)
            if len(seen_j) > 4:
                break
            V = S1[j][disj[:, 0]] + S1[j][disj[:, 1]]
            keep = np.flatnonzero(V > cut)
            if len(keep) > 40:
                keep = keep[np.argsort(-V[keep])[:40]]
            for k in keep:
                pr_ll.append(float(V[k]))
                pr_h.append(((j, int(disj[k, 0])), (j, int(disj[k, 1]))))
        n2 = len(pr_ll)
        if n2:
            order = np.argsort(-np.array(pr_ll))[:30]
            for k in order:
                ps2 = pr_h[k]
                iv = [(int(A[q]), int(B[q])) for _, q in ps2]
                for u in range(M):
                    j3, q3 = int(js[u]), int(qs[u])
                    if (j3, q3) in ps2:
                        continue
                    if pr_ll[k] + fq[u] < cut:
                        break
                    a3, b3 = int(A[q3]), int(B[q3])
                    if all(b3 <= a or a3 >= b for a, b in iv):
                        pr_ll.append(pr_ll[k] + float(fq[u]))
                        pr_h.append((ps2[0], ps2[1], (j3, q3)))
        pr_ll = np.array(pr_ll) if pr_ll else np.zeros(0)
        mx = max(0.0, flat.max(), pr_ll.max() if len(pr_ll) else -np.inf)
        w0 = math.exp(0.0 - mx)
        W1 = np.exp(S1 - mx)
        W2 = np.exp(pr_ll - mx)
        tot = w0 + W1.sum() + W2.sum()
        out = []
        thr = top * tot
        if w0 > thr:
            out.append((w0 / tot, ()))
        for j, q in zip(*np.nonzero(W1 > thr)):
            out.append((W1[j, q] / tot, ((int(j), int(q)),)))
        for k in np.flatnonzero(W2 > thr):
            out.append((W2[k] / tot, pr_h[k]))
        out.sort(key=lambda x: -x[0])
        return out, 0.0, base + mx + math.log(tot)

    # ---------------------------------------------------------------- per-sector hypotheses (v4 + overlapping triples)
    def sector_hyps(self, s, codes, M=24, M3=8):
        """J's enumeration (singles, pairs, same-qutrit pairs, disjoint triples) plus overlapping triples of distinct
        qutrits among the M3 best singles.  Returns (list of (weight, procs) normalised over all, log evidence)."""
        out, pf, lev = self.sector_post5(s, codes, M=M, top=self.top5)
        if not self.triples:
            return out, lev
        LL = self.LL[s]
        K = self.K[s]
        ks = np.arange(K)
        LE = LL[0, ks, codes]
        A, B = self.ab[s]
        n = self.n
        L1 = LL[1:1 + n][:, ks, codes]
        D1 = L1 - LE[None, :]
        P1 = np.concatenate([np.zeros((n, 1)), np.cumsum(D1, axis=1)], axis=1)
        S1 = P1[:, B] - P1[:, A] + self.lprior[s]
        flat = S1.ravel()
        M3 = min(M3, flat.size)
        topi = np.argpartition(-flat, M3 - 1)[:M3]
        topi = topi[np.argsort(-flat[topi])]
        js = topi // S1.shape[1]
        qs = topi % S1.shape[1]
        base = LE.sum()
        tri_ll, tri_h = [], []
        for u, v, w_ in itertools.combinations(range(M3), 3):
            jj = (int(js[u]), int(js[v]), int(js[w_]))
            if len(set(jj)) < 3:
                continue
            iv = [(int(A[qs[x]]), int(B[qs[x]])) for x in (u, v, w_)]
            ov = [max(iv[x][0], iv[y][0]) < min(iv[x][1], iv[y][1]) for x, y in ((0, 1), (0, 2), (1, 2))]
            if sum(ov) < 2:
                continue                  # not connected in time: J's pairs and disjoint triples cover it
            ll = float(self.lprior[s][jj[0], qs[u]] + self.lprior[s][jj[1], qs[v]] + self.lprior[s][jj[2], qs[w_]])
            for k in range(K):
                act = [jj[x] for x in range(3) if iv[x][0] <= k < iv[x][1]]
                ll += self._ll_set(s, act, k, codes[k]) - LE[k]
            tri_ll.append(ll)
            tri_h.append(((jj[0], int(qs[u])), (jj[1], int(qs[v])), (jj[2], int(qs[w_]))))
        if not tri_ll:
            return out, lev
        # out holds weights normalised to J's total exp(lev - base); add the triples and renormalise
        tri_ll = np.array(tri_ll)
        mx = max(lev - base, tri_ll.max())
        w_old = math.exp(lev - base - mx)
        wt = np.exp(tri_ll - mx)
        tot = w_old + wt.sum()
        new = [(w * w_old / tot, p) for w, p in out]
        thr = self.top5
        for x, h in zip(wt / tot, tri_h):
            if x > thr:
                new.append((float(x), h))
        new.sort(key=lambda z: -z[0])
        return new, base + mx + math.log(tot)

    # ---------------------------------------------------------------- joint fatal model over both sectors
    def _hyp_dist(self, s, procs):
        key = (s, procs)
        r = self.comb_cache.get(key)
        if r is not None:
            return r
        dist = {(False, ()): 1.0}
        for pc in procs:
            pdl = self.pd[s].get(pc)
            if not pdl:
                dist = {}
                break
            nd = defaultdict(float)
            for (sh, sp), w in dist.items():
                for (w2, sh2, sp2) in pdl:
                    nd[(sh or sh2, self.merge(sp, sp2))] += w * w2
            dist = dict(nd)
        if len(self.comb_cache) > 200000:
            self.comb_cache = {}
        self.comb_cache[key] = dist
        return dist

    def explain5(self, codes, max_hyp=40):
        post = {}
        dists = {}
        ev = 0.0
        for s in 'XZ':
            hl, lev = self.sector_hyps(s, codes[s])
            post[s] = hl[:max_hyp]
            ev += lev
            d = defaultdict(float)
            for w, procs in hl:
                if w < 1e-9:
                    break
                for k, x in self._hyp_dist(s, tuple(procs)).items():
                    d[k] += w * x
            dists[s] = d
        p_span = p_shift = p_sil = 0.0
        sh_x = sum(w for (sh, b), w in dists['X'].items() if sh)
        sh_z = sum(w for (sh, b), w in dists['Z'].items() if sh)
        p_shift = 1 - (1 - sh_x) * (1 - sh_z)
        LX = [(w, b) for (sh, b), w in dists['X'].items() if not sh and w > 1e-11]
        LZ = [(w, b) for (sh, b), w in dists['Z'].items() if not sh and w > 1e-11]
        for wx, bx in LX:
            for wz, bz in LZ:
                w = wx * wz
                if w < 1e-11:
                    continue
                b = self.merge(bx, bz)
                f = self.fat_cache.get(b)
                if f is None:
                    f = self.fat_cache[b] = in_span(b, self.ONES)
                if f:
                    p_span += w
                else:
                    p_sil += w * self.p_complete(b)
        est = 0.5 * p_span + 1.0 * p_shift + 0.5 * p_sil
        res = dict(p_span=p_span, p_shift=p_shift, p_sil=p_sil, est_cat=est, ev=ev,
                   map={s: post[s][0] if post[s] else None for s in 'XZ'})
        return res, post
