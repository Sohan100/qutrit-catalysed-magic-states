"""Exact complementary-gap decoder for the X sector of the catalysed pass on a lifted graph (main session).

The X-sector decoding problem has two labels per error mechanism: the observable O (time dependent, so some cycles of
the decoding graph flip it) and lambda (the parity of single-gate control flips, a virtual detector that is 0 in every
accepted shot).  Every mechanism of the mirror's detector error model touches at most two regular detectors besides
lambda, so it is an edge (u, v) or a boundary edge (u, B) with labels (o, l), or a detector-free mechanism with labels
(o, l) (a "free cycle", e.g. the lambda masking channel).

Exactness.  For a fixed set T of fired detectors and a parity target s = (a, b), let OPT(s) be the minimum weight of a
mechanism set with boundary T and label parity s.  Any such set splits into edge-disjoint paths that pair up T (or end
on B) and edge-disjoint cycles, so OPT(s) is at least the best pairing in which each pair costs its shortest walk of a
chosen parity (shortest paths on the 4-sheet lift of the graph) plus at most two cycles of nonzero parity (the
cheapest closed walk of each parity class).  Conversely the symmetric difference of such walks and cycles has boundary
T, the same parity and at most that weight.  Hence the pairing dynamic program below returns OPT(s) exactly, the same
value as the integer program of post/ilpdec.py, at a tiny fraction of the cost.

    lg = LiftGap(mirror, drop_dets=flag_cols)        # mirror from post.mirror.build_mirror(..., 'X', lam_det=True)
    pred, gap_db = lg.decode(synd)                   # synd: (shots, ndet_mirror) uint8, as for ILPGap
    lg.min_logical_db()                              # gap of the empty syndrome
"""
import math

import numpy as np
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

try:
    import numba
    _jit = numba.njit(cache=True)
except Exception:          # pragma: no cover
    numba = None
    _jit = lambda f: f    # noqa: E731

INF = 1e300


@_jit
def _pair_dp(idx, nfire, Dp, DB, C):
    """idx: fired regular-node ids (nfire), Dp[u, v, s]: walk distance from (u,0) to (v,s), DB[u, s]: to (B, s),
    C[s]: cheapest closed walk of parity s.  Returns G[s] (4,) minimum weights per parity s = 2*O + lambda."""
    n = nfire
    full = (1 << n) - 1
    f = np.full(((1 << n), 4), INF)
    f[0, 0] = 0.0
    for mask in range(full + 1):
        best = INF
        for s in range(4):
            if f[mask, s] < best:
                best = f[mask, s]
        if best >= INF:
            continue
        if mask == full:
            continue
        i = 0
        while (mask >> i) & 1:
            i += 1
        ui = idx[i]
        m1 = mask | (1 << i)
        for s in range(4):
            fs = f[mask, s]
            if fs >= INF:
                continue
            for t in range(4):
                w = fs + DB[ui, t]
                if w < f[m1, s ^ t]:
                    f[m1, s ^ t] = w
            for j in range(i + 1, n):
                if (mask >> j) & 1:
                    continue
                uj = idx[j]
                m2 = m1 | (1 << j)
                for t in range(4):
                    w = fs + Dp[ui, uj, t]
                    if w < f[m2, s ^ t]:
                        f[m2, s ^ t] = w
    F = f[full].copy()
    G = F.copy()
    for s in range(4):
        for c in range(1, 4):
            w = F[s ^ c] + C[c]
            if w < G[s]:
                G[s] = w
        for c in range(1, 4):
            for c2 in range(c + 1, 4):
                w = F[s ^ c ^ c2] + C[c] + C[c2]
                if w < G[s]:
                    G[s] = w
    return G


@_jit
def _pair_sum(idx, nfire, Gp, GB):
    """Sum-product version of _pair_dp: Gp[u, v, s] walk sums (odds products) from (u,0) to (v,s), GB[u, s] to the
    boundary.  Returns F[s], the summed odds of all pairings of the fired nodes with total parity s."""
    n = nfire
    full = (1 << n) - 1
    f = np.zeros(((1 << n), 4))
    f[0, 0] = 1.0
    for mask in range(full + 1):
        tot = f[mask, 0] + f[mask, 1] + f[mask, 2] + f[mask, 3]
        if tot == 0.0 or mask == full:
            continue
        i = 0
        while (mask >> i) & 1:
            i += 1
        ui = idx[i]
        m1 = mask | (1 << i)
        for s in range(4):
            fs = f[mask, s]
            if fs == 0.0:
                continue
            for t in range(4):
                f[m1, s ^ t] += fs * GB[ui, t]
            for j in range(i + 1, n):
                if (mask >> j) & 1:
                    continue
                uj = idx[j]
                m2 = m1 | (1 << j)
                for t in range(4):
                    f[m2, s ^ t] += fs * Gp[ui, uj, t]
    return f[full].copy()


class LiftGap:
    def __init__(self, m, drop_dets=(), merge=True, lam_idx=None):
        dem = m.circuit.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
        nd_all = dem.num_detectors
        drop = set(int(x) for x in drop_dets)
        if lam_idx is None:
            lam = [j for j, s in enumerate(getattr(m, 'det_src', [])) if s[0] == 'lam']
            lam_idx = lam[0] if lam else None
        self.lam = lam_idx
        regs = [d for d in range(nd_all) if d not in drop and d != lam_idx]
        self.regs = np.array(regs, dtype=np.int64)
        node = {d: i for i, d in enumerate(regs)}
        nr = len(regs)
        B = nr
        self.nr = nr
        # merge mechanisms by (detector set, o, l)
        mech = {}
        nhyper = 0
        hyper_p = 0.0
        for inst in dem.flattened():
            if inst.type != 'error':
                continue
            dset, o = set(), 0
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    dset ^= {t.val}
                elif t.is_logical_observable_id() and t.val == 0:
                    o ^= 1
            dset -= drop
            l = 0
            if lam_idx is not None and lam_idx in dset:
                l = 1
                dset.discard(lam_idx)
            if len(dset) > 2:
                nhyper += 1
                hyper_p += inst.args_copy()[0]
                continue
            if not dset and not o and not l:
                continue
            key = (tuple(sorted(node[d] for d in dset)), o, l)
            p = inst.args_copy()[0]
            q = mech.get(key)
            if q is None:
                mech[key] = p
            elif merge:
                mech[key] = q + p - 2 * q * p
            else:
                mech[key] = max(q, p)
        self.notes = dict(hyperedges_dropped=nhyper, hyper_p=hyper_p, mechanisms=len(mech))
        self.mech = mech
        # lifted graph: node 4*v + s, v in 0..nr (B = nr), s = 2*o + l
        wmin = {}
        free = np.full(4, INF)
        for (ds, o, l), p in mech.items():
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            w = math.log((1 - p) / p)
            t = 2 * o + l
            if len(ds) == 0:
                free[t] = min(free[t], w)
                continue
            u, v = (ds[0], ds[1]) if len(ds) == 2 else (ds[0], B)
            for s in range(4):
                a, b = 4 * u + s, 4 * v + (s ^ t)
                for x, y in ((a, b), (b, a)):
                    if w < wmin.get((x, y), INF):
                        wmin[(x, y)] = w
        rows = np.array([k[0] for k in wmin], dtype=np.int64)
        cols = np.array([k[1] for k in wmin], dtype=np.int64)
        data = np.array(list(wmin.values()))
        N = 4 * (nr + 1)
        G = csr_matrix((data, (rows, cols)), shape=(N, N))
        src = 4 * np.arange(nr + 1)
        dist = dijkstra(G, directed=True, indices=src)          # (nr+1, N)
        dist = np.where(np.isfinite(dist), dist, INF)
        Dfull = dist.reshape(nr + 1, nr + 1, 4)                  # [v, u, s]: (v,0) -> (u,s)
        self.Dp = np.ascontiguousarray(Dfull[:nr, :nr, :])
        self.DB = np.ascontiguousarray(Dfull[:nr, nr, :])
        C = free.copy()
        for v in range(nr + 1):
            for s in range(1, 4):
                C[s] = min(C[s], Dfull[v, v, s])
        C[0] = 0.0
        self.C = C
        self.cache = {}
        self.N = N
        self._lift = (rows, cols, data)
        self._soft = None

    def _soft_setup(self):
        """Walk sums on the lift: G = (I - A)^-1 with A the odds-weighted lifted adjacency (parallel mechanisms of the
        same label merged), and the vacuum sums Vac[s] of closed configurations that touch no fired detector
        (cycle sums of post/cycles.py, up to products of two cycles)."""
        from post.cycles import cycle_sums
        N, nr = self.N, self.nr
        A = np.zeros((N, N))
        for (ds, o, l), p in self.mech.items():
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            x = p / (1 - p)
            t = 2 * o + l
            if len(ds) == 0:
                continue
            u, v = (ds[0], ds[1]) if len(ds) == 2 else (ds[0], nr)
            for s_ in range(4):
                a, b = 4 * u + s_, 4 * v + (s_ ^ t)
                A[a, b] += x
                A[b, a] += x
        G = np.linalg.inv(np.eye(N) - A)
        Gr = G[4 * np.arange(nr + 1)].reshape(nr + 1, nr + 1, 4)
        self.Gp = np.ascontiguousarray(Gr[:nr, :nr, :])
        self.GB = np.ascontiguousarray(Gr[:nr, nr, :])
        S, _, _ = cycle_sums(self, extra_db=40, max_len=14)
        vac = np.zeros(4)
        vac[0] = 1.0
        for a in range(1, 4):
            vac[a] += S[a]
        for a in range(1, 4):
            for b in range(a + 1, 4):
                vac[a ^ b] += S[a] * S[b]
        self.vac = vac
        self.S = S
        self._soft = True

    def soft_weights(self, s_row):
        """(W0, W1): summed odds of the explanations of syndrome s_row in each observable class (lambda as observed)."""
        if self._soft is None:
            self._soft_setup()
        idx = np.flatnonzero(s_row[:self.nr]).astype(np.int64)
        lam_obs = int(s_row[self.nr]) if len(s_row) > self.nr else 0
        F = _pair_sum(idx, len(idx), self.Gp, self.GB)
        W = np.zeros(4)
        for s_ in range(4):
            for t in range(4):
                W[s_ ^ t] += F[s_] * self.vac[t]
        return W[0 + lam_obs], W[2 + lam_obs]

    def soft_decode(self, synd):
        """Per shot: (pred, p_wrong) with p_wrong = W_other / (W0 + W1), the multiplicity-aware posterior error."""
        synd = np.asarray(synd, dtype=np.uint8)
        S = synd.shape[0]
        cols = list(self.regs) + ([self.lam] if self.lam is not None else [])
        X = synd[:, cols]
        if self.lam is None:
            X = np.concatenate([X, np.zeros((S, 1), dtype=np.uint8)], axis=1)
        pred = np.zeros(S, dtype=np.uint8)
        pw = np.zeros(S)
        cache = {}
        for i in range(S):
            key = X[i].tobytes()
            r = cache.get(key)
            if r is None:
                r = self.soft_weights(X[i])
                cache[key] = r
            w0, w1 = r
            tot = w0 + w1
            pred[i] = 1 if w1 > w0 else 0
            pw[i] = (min(w0, w1) / tot) if tot > 0 else 0.5
        return pred, pw

    def weights(self, s_row):
        """s_row: syndrome over the kept detectors (regular nodes) -> (w0, w1) in natural-log units."""
        idx = np.flatnonzero(s_row[:self.nr]).astype(np.int64)
        lam_obs = int(s_row[self.nr]) if len(s_row) > self.nr else 0
        if len(idx) > 22:
            raise ValueError('LiftGap: %d fired detectors' % len(idx))
        G = _pair_dp(idx, len(idx), self.Dp, self.DB, self.C)
        return G[0 + lam_obs], G[2 + lam_obs]

    def decode(self, synd):
        synd = np.asarray(synd, dtype=np.uint8)
        S = synd.shape[0]
        cols = list(self.regs) + ([self.lam] if self.lam is not None else [])
        X = synd[:, cols]
        if self.lam is None:
            X = np.concatenate([X, np.zeros((S, 1), dtype=np.uint8)], axis=1)
        pred = np.zeros(S, dtype=np.uint8)
        gap = np.zeros(S)
        for i in range(S):
            key = X[i].tobytes()
            r = self.cache.get(key)
            if r is None:
                r = self.weights(X[i])
                self.cache[key] = r
            w0, w1 = r
            pred[i] = 1 if w1 < w0 else 0
            lo, hi = min(w0, w1), max(w0, w1)
            if lo >= INF:
                gap[i] = 0.0
            elif hi >= INF:
                gap[i] = 999.0
            else:
                gap[i] = (hi - lo) * 10.0 / math.log(10.0)
        return pred, gap

    def min_logical_db(self):
        w0, w1 = self.weights(np.zeros(self.nr + 1, dtype=np.uint8))
        return (w1 - w0) * 10.0 / math.log(10.0)


# ---------------------------------------------------------------------------------------------------------------
# LiftGap2 (main session): constraint detectors and hyperedges.
#
# Constraint detectors are detectors whose value is 0 in every accepted shot and that are touched only by mechanisms
# that must cancel in pairs: the window markers of post/mirror.py (rej_mode='mark') and post-selected witness
# detectors.  Mechanisms are grouped by the set of constraint detectors they touch; two mechanisms of the same group
# form a composite (symmetric difference of their regular detectors, labels added, probability p_a p_b).  Composites
# and base mechanisms with at most two regular detectors are edges of the lifted graph; the others (and true
# hyperedges) form a list H that the decoder enumerates (at most one element of H per explanation):
#
#     OPT(s, c) = min( OPT_graph(s, c),  min_{h in H} w_h + OPT_graph(s xor d(h), c xor t(h)) ).
#
# Explanations that use two elements of H or three constraint-touching mechanisms are left out (their weight is at
# least that of four faults on one column).

@_jit
def _xor_sorted(a, b):
    out = np.empty(len(a) + len(b), dtype=np.int64)
    i = j = k = 0
    while i < len(a) and j < len(b):
        if a[i] < b[j]:
            out[k] = a[i]; i += 1; k += 1
        elif a[i] > b[j]:
            out[k] = b[j]; j += 1; k += 1
        else:
            i += 1; j += 1
    while i < len(a):
        out[k] = a[i]; i += 1; k += 1
    while j < len(b):
        out[k] = b[j]; j += 1; k += 1
    return out[:k]


@_jit
def _touches(idx, d):
    # main session 2026-10-05: a hyper element that touches no fired detector enters only as a closed configuration,
    # which the free-cycle costs C (min) and the vacuum sums (soft) already contain; skipping it avoids a full pairing
    # program per element and shot (and a double count in the soft sum)
    for a in range(len(d)):
        for b in range(len(idx)):
            if idx[b] == d[a]:
                return True
    return False


@_jit
def _min_with_H(idx, Dp, DB, C, Hdet, Hlen, Ht, Hw, maxn):
    G = _pair_dp(idx, len(idx), Dp, DB, C)
    best = G.copy()
    for h in range(len(Hw)):
        d = Hdet[h, :Hlen[h]]
        if not _touches(idx, d):
            continue
        s2 = _xor_sorted(idx, d)
        if len(s2) > maxn:
            continue
        G2 = _pair_dp(s2, len(s2), Dp, DB, C)
        t = Ht[h]
        for s_ in range(4):
            v = G2[s_ ^ t] + Hw[h]
            if v < best[s_]:
                best[s_] = v
    return best


@_jit
def _sum_with_H(idx, Gp, GB, Hdet, Hlen, Ht, Hx, maxn):
    F = _pair_sum(idx, len(idx), Gp, GB)
    tot = F.copy()
    for h in range(len(Hx)):
        d = Hdet[h, :Hlen[h]]
        if not _touches(idx, d):
            continue
        s2 = _xor_sorted(idx, d)
        if len(s2) > maxn:
            continue
        F2 = _pair_sum(s2, len(s2), Gp, GB)
        t = Ht[h]
        for s_ in range(4):
            tot[s_] += Hx[h] * F2[s_ ^ t]
    return tot


class LiftGap2(LiftGap):
    def __init__(self, m, drop_dets=(), constraint_dets=None, merge=True, lam_idx=None, maxn=18):
        dem = m.circuit.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
        nd_all = dem.num_detectors
        drop = set(int(x) for x in drop_dets)
        if lam_idx is None:
            lam = [j for j, s_ in enumerate(getattr(m, 'det_src', [])) if s_[0] == 'lam']
            lam_idx = lam[0] if lam else None
        self.lam = lam_idx
        cons = set(int(x) for x in (constraint_dets or ()))
        cons |= set(j for j, s_ in enumerate(getattr(m, 'det_src', [])) if s_[0] == 'rej')
        self.cons = sorted(cons)
        regs = [d for d in range(nd_all) if d not in drop and d != lam_idx and d not in cons]
        self.regs = np.array(regs, dtype=np.int64)
        node = {d: i for i, d in enumerate(regs)}
        nr = len(regs)
        self.nr = nr
        self.maxn = maxn

        def comb(q, p):
            return q + p - 2 * q * p

        base = {}
        hyper = {}
        groups = {}
        for inst in dem.flattened():
            if inst.type != 'error':
                continue
            dset, o = set(), 0
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    dset ^= {t.val}
                elif t.is_logical_observable_id() and t.val == 0:
                    o ^= 1
            dset -= drop
            l = 0
            if lam_idx is not None and lam_idx in dset:
                l = 1
                dset.discard(lam_idx)
            csig = frozenset(dset & cons)
            reg = tuple(sorted(node[d] for d in dset - cons))
            p = inst.args_copy()[0]
            if csig:
                groups.setdefault(csig, []).append((reg, o, l, p))
                continue
            if not reg and not o and not l:
                continue
            key = (reg, o, l)
            tgt = base if len(reg) <= 2 else hyper
            tgt[key] = comb(tgt.get(key, 0.0), p) if merge else max(tgt.get(key, 0.0), p)
        ncomp = 0
        for csig, lst in groups.items():
            for i in range(len(lst)):
                for j in range(i + 1, len(lst)):
                    ra, oa, la, pa = lst[i]
                    rb, ob, lb, pb = lst[j]
                    reg = tuple(sorted(set(ra) ^ set(rb)))
                    o, l, p = oa ^ ob, la ^ lb, pa * pb
                    if not reg and not o and not l:
                        continue
                    key = (reg, o, l)
                    tgt = base if len(reg) <= 2 else hyper
                    tgt[key] = comb(tgt.get(key, 0.0), p)
                    ncomp += 1
        self.mech = base
        self.hyper = hyper
        self.notes = dict(mechanisms=len(base), hyper=len(hyper), composites=ncomp,
                          constraint_groups=len(groups), constraints=len(self.cons))
        # lifted graph of the base mechanisms
        B = nr
        wmin = {}
        free = np.full(4, INF)
        for (ds, o, l), p in base.items():
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            w = math.log((1 - p) / p)
            t = 2 * o + l
            if len(ds) == 0:
                free[t] = min(free[t], w)
                continue
            u, v = (ds[0], ds[1]) if len(ds) == 2 else (ds[0], B)
            for s_ in range(4):
                a, b = 4 * u + s_, 4 * v + (s_ ^ t)
                for x, y in ((a, b), (b, a)):
                    if w < wmin.get((x, y), INF):
                        wmin[(x, y)] = w
        rows = np.array([k[0] for k in wmin], dtype=np.int64)
        cols = np.array([k[1] for k in wmin], dtype=np.int64)
        data = np.array(list(wmin.values()))
        N = 4 * (nr + 1)
        Gm = csr_matrix((data, (rows, cols)), shape=(N, N))
        dist = dijkstra(Gm, directed=True, indices=4 * np.arange(nr + 1))
        dist = np.where(np.isfinite(dist), dist, INF)
        Dfull = dist.reshape(nr + 1, nr + 1, 4)
        self.Dp = np.ascontiguousarray(Dfull[:nr, :nr, :])
        self.DB = np.ascontiguousarray(Dfull[:nr, nr, :])
        C = free.copy()
        for v in range(nr + 1):
            for s_ in range(1, 4):
                C[s_] = min(C[s_], Dfull[v, v, s_])
        C[0] = 0.0
        self.C = C
        self.N = N
        # hyper list arrays
        H = sorted(hyper.items(), key=lambda kv: -kv[1])
        L = max([len(k[0]) for k, _ in H], default=1)
        self.Hdet = np.zeros((max(len(H), 1), L), dtype=np.int64)
        self.Hlen = np.zeros(max(len(H), 1), dtype=np.int64)
        self.Ht = np.zeros(max(len(H), 1), dtype=np.int64)
        self.Hw = np.full(max(len(H), 1), INF)
        self.Hx = np.zeros(max(len(H), 1))
        for i, ((ds, o, l), p) in enumerate(H):
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            self.Hdet[i, :len(ds)] = ds
            self.Hlen[i] = len(ds)
            self.Ht[i] = 2 * o + l
            self.Hw[i] = math.log((1 - p) / p)
            self.Hx[i] = p / (1 - p)
        if not H:
            self.Hw = self.Hw[:0]; self.Hx = self.Hx[:0]
        # free cycles through one hyper element (completed by base walks)
        for i in range(len(self.Hw)):
            d = self.Hdet[i, :self.Hlen[i]].copy()
            if len(d) > maxn:
                continue
            G2 = _pair_dp(d, len(d), self.Dp, self.DB, self.C)
            for s_ in range(1, 4):
                C[s_] = min(C[s_], self.Hw[i] + G2[s_ ^ self.Ht[i]])
        self.C = C
        self.cache = {}
        self._soft = None

    def _clusters(self, idx, margin=10.0):
        """Split fired detectors into clusters: u and v are linked when their shortest walk is shorter than their two
        boundary walks plus a margin (nats), so that pairings across clusters never compete."""
        n = len(idx)
        dmin = self.Dp[np.ix_(idx, idx)].min(axis=2)
        db = self.DB[idx].min(axis=1)
        link = dmin < (db[:, None] + db[None, :] + margin)
        lab = -np.ones(n, dtype=np.int64)
        c = 0
        for i in range(n):
            if lab[i] >= 0:
                continue
            stack = [i]
            lab[i] = c
            while stack:
                u = stack.pop()
                for v in np.flatnonzero(link[u]):
                    if lab[v] < 0:
                        lab[v] = c
                        stack.append(v)
            c += 1
        return [idx[lab == k] for k in range(c)]

    def weights(self, s_row):
        idx = np.flatnonzero(s_row[:self.nr]).astype(np.int64)
        lam_obs = int(s_row[self.nr]) if len(s_row) > self.nr else 0
        if len(idx) > self.maxn:
            # more fired detectors than the pairing program takes: gap 0, the shot is rejected at any cut (review:
            # a cluster split is not safe for the other-class weight)
            self.n_overflow = getattr(self, 'n_overflow', 0) + 1
            return 0.0, 0.0
        if False:
            cl = self._clusters(idx)
            G = np.array([0.0, INF, INF, INF])
            for x in cl:
                Gx = _pair_dp(np.ascontiguousarray(x), len(x), self.Dp, self.DB, np.array([0.0, INF, INF, INF]))
                Gn = np.full(4, INF)
                for a in range(4):
                    for b in range(4):
                        if G[a] + Gx[b] < Gn[a ^ b]:
                            Gn[a ^ b] = G[a] + Gx[b]
                G = Gn
            # free cycles once on top
            Gc = G.copy()
            for s_ in range(4):
                for c_ in range(1, 4):
                    Gc[s_] = min(Gc[s_], G[s_ ^ c_] + self.C[c_])
            return Gc[0 + lam_obs], Gc[2 + lam_obs]
        G = _min_with_H(idx, self.Dp, self.DB, self.C, self.Hdet, self.Hlen, self.Ht, self.Hw, self.maxn)
        return G[0 + lam_obs], G[2 + lam_obs]

    def _soft_setup(self):
        from post.cycles import cycle_sums
        N, nr = self.N, self.nr
        A = np.zeros((N, N))
        for (ds, o, l), p in self.mech.items():
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            x = p / (1 - p)
            t = 2 * o + l
            if len(ds) == 0:
                continue
            u, v = (ds[0], ds[1]) if len(ds) == 2 else (ds[0], nr)
            for s_ in range(4):
                a, b = 4 * u + s_, 4 * v + (s_ ^ t)
                A[a, b] += x
                A[b, a] += x
        # pair sums use walks that avoid the boundary node B (a walk u -> B -> v is the pairing (u,B),(v,B) and is
        # counted there), and boundary sums use first-arrival walks into B (independent review, 2026-10-04)
        nb = 4 * nr
        Gn = np.linalg.inv(np.eye(nb) - A[:nb, :nb])
        self.Gp = np.ascontiguousarray(Gn[4 * np.arange(nr)].reshape(nr, nr, 4))
        self.GB = np.ascontiguousarray(Gn[4 * np.arange(nr)] @ A[:nb, nb:])
        # closed-walk sums: -log(I - A) = sum_L A^L / L counts every oriented cycle once (L starting points / L);
        # half of the trace over the start sheet gives the unoriented cycle sums per parity (simple cycles to leading
        # order; walks that revisit a node enter at relative order x_e).  A is symmetric: eigendecomposition.
        ev, U = np.linalg.eigh(A)
        Lg = (U * (-np.log1p(-ev))) @ U.T
        S = np.zeros(4)
        for v in range(nr + 1):
            for s_ in range(1, 4):
                S[s_] += 0.5 * Lg[4 * v, 4 * v + s_]
        for (ds, o, l), p in self.mech.items():
            if len(ds) == 0 and (o or l):
                p = min(max(p, 1e-300), 0.5 - 1e-12)
                S[2 * o + l] += p / (1 - p)
        # one hyper element completed by base walks
        for i in range(len(self.Hx)):
            d = self.Hdet[i, :self.Hlen[i]].copy()
            if len(d) > self.maxn:
                continue
            F2 = _pair_sum(d, len(d), self.Gp, self.GB)
            for s_ in range(1, 4):
                S[s_] += self.Hx[i] * F2[s_ ^ self.Ht[i]]
        vac = np.zeros(4)
        vac[0] = 1.0
        for a in range(1, 4):
            vac[a] += S[a]
        for a in range(1, 4):
            for b in range(a + 1, 4):
                vac[a ^ b] += S[a] * S[b]
        self.vac = vac
        self.S = S
        self._soft = True

    def soft_weights(self, s_row):
        if self._soft is None:
            self._soft_setup()
        idx = np.flatnonzero(s_row[:self.nr]).astype(np.int64)
        lam_obs = int(s_row[self.nr]) if len(s_row) > self.nr else 0
        if len(idx) > self.maxn:
            return 1.0, 1.0
        if False:
            cl = self._clusters(idx)
            F = np.array([1.0, 0.0, 0.0, 0.0])
            for x in cl:
                Fx = _pair_sum(np.ascontiguousarray(x), len(x), self.Gp, self.GB)
                Fn = np.zeros(4)
                for a in range(4):
                    for b in range(4):
                        Fn[a ^ b] += F[a] * Fx[b]
                F = Fn
        else:
            F = None
        if F is None:
            F = _sum_with_H(idx, self.Gp, self.GB, self.Hdet, self.Hlen, self.Ht, self.Hx, self.maxn)
        W = np.zeros(4)
        for s_ in range(4):
            for t in range(4):
                W[s_ ^ t] += F[s_] * self.vac[t]
        return W[0 + lam_obs], W[2 + lam_obs]
