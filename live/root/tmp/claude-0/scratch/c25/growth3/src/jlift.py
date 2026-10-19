"""Joint complementary-gap decoder on the 4-sheet lift, with clusters (agent G3).

Why.  The X sector of the pass has a time-dependent observable (Z of every column qubit at its gate-1 reference tick
xor Zbar at the end) and the lambda label, so its decoding graph has cycles of odd observable parity and the
boundary trick of matching (post/mirror._gap_dem) has to drop edges (36 edges of total probability 0.15 per shot on
the dev17l pass alone).  post/liftgap.py LiftGap2 solves this exactly on the 4-sheet lift (labels O and lambda) with a
pairing program over the fired detectors, which is exponential in their number: fine for the pass (a few fired
detectors), impossible for the pass plus the growth (about 20 more per sector at p = 1e-3).

What.  The decoding graph is the split graph of interface.py: the production mirror of the pass (mechanisms,
lambda, constraint composites and hyperedges exactly as LiftGap2 reads them), the growth from a perfect patch (stim's
graphlike decomposition, as matching uses it) and one zero-weight edge per S check between the pass's FINAL detector
and the growth's first-round detector of that check.  Labels: O = observable of the pass mirror (gate-1 reference xor
Zbar of the patch at the hand-over) xor observable of the growth (Zbar of the patch at the hand-over xor Zbar of the
15 x 15 code at the end), so O is the observable of the whole protocol; lambda as in LiftGap2.  Per shot:
  1. minimum-weight matching on the base graph (labels ignored) pairs the fired detectors;
  2. clusters = the matched pairs, then repeatedly merged: clusters i and j merge when a fired a in i and b in j have
     D(a, b) <= w(a) + w(b) + delta, w = the weight of each one's matched path and delta = the current complementary
     gap (capped at dmax nats), until nothing merges;
  3. per cluster the exact pairing program of LiftGap2 on the lift distances gives the best weight per label class;
     clusters combine by a min-plus convolution over the labels, then the free cycles (and at most one hyperedge of
     the pass, as LiftGap2) are added.
Any explanation that pairs detectors of different clusters costs, by the merge rule, more than the best one plus
the gap (for alternating re-pairings of two matched pairs this is a bound, for longer re-pairing cycles it is the
usual assumption of cluster decoders).  Clusters larger than maxn give gap 0 (the shot is rejected at every cut),
as LiftGap2 does.

    J = JLift(mirror, G_circ, iface_pairs, drop_dets=..., constraint_dets=...)
    pred, gap_db = J.decode(synd)          # synd: (S, nm + ng) rows = mirror syndromes | growth syndromes
"""
import math

import numpy as np
import pymatching
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

import common  # noqa: F401
from post.liftgap import _pair_dp, _xor_sorted, _touches, INF  # noqa: E402

C0 = np.array([0.0, INF, INF, INF])


def conv(G1, G2):
    out = np.full(4, INF)
    for a in range(4):
        if G1[a] >= INF:
            continue
        for b in range(4):
            v = G1[a] + G2[b]
            if v < out[a ^ b]:
                out[a ^ b] = v
    return out


class JLift:
    def __init__(self, mirror=None, gcirc=None, iface=(), drop_dets=(), constraint_dets=None, maxn=18, dmax=40.0,
                 merge=True):
        """mirror: SectorMirror of the pass (or None); gcirc: stim circuit of the growth from a perfect patch (or
        None); iface: list of (mirror detector index, growth detector index) zero-weight edges."""
        self.maxn = maxn
        self.dmax = dmax
        nm = len(mirror.det_src) if mirror is not None else 0
        self.nm = nm

        def comb(q, p):
            return q + p - 2 * q * p

        base, hyper, groups = {}, {}, {}
        lam_idx = None
        cons = set()
        drop = set(int(x) for x in drop_dets)
        if mirror is not None:
            lam = [j for j, s_ in enumerate(mirror.det_src) if s_[0] == 'lam']
            lam_idx = lam[0] if lam else None
            cons = set(int(x) for x in (constraint_dets or ()))
            cons |= set(j for j, s_ in enumerate(mirror.det_src) if s_[0] == 'rej')
        self.lam = lam_idx
        self.cons = sorted(cons)
        regs_m = [d for d in range(nm) if d not in drop and d != lam_idx and d not in cons]
        ng = gcirc.num_detectors if gcirc is not None else 0
        self.ng = ng
        regs = regs_m + [nm + k for k in range(ng)]
        self.regs = np.array(regs, dtype=np.int64)
        node = {d: i for i, d in enumerate(regs)}
        nr = len(regs)
        self.nr = nr
        # ---- pass mechanisms, exactly as LiftGap2.__init__
        if mirror is not None:
            dem = mirror.circuit.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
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
        # ---- growth mechanisms: stim's graphlike components (as matching)
        ngh = 0
        if gcirc is not None:
            dg = gcirc.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
            for inst in dg.flattened():
                if inst.type != 'error':
                    continue
                p = inst.args_copy()[0]
                comps = [[]]
                for t in inst.targets_copy():
                    if t.is_separator():
                        comps.append([])
                    else:
                        comps[-1].append(t)
                for comp in comps:
                    ds = tuple(sorted(node[nm + t.val] for t in comp if t.is_relative_detector_id()))
                    o = 1 if sum(1 for t in comp if t.is_logical_observable_id() and t.val == 0) % 2 else 0
                    if not ds and not o:
                        continue
                    key = (ds, o, 0)
                    tgt = base if len(ds) <= 2 else hyper
                    if len(ds) > 2:
                        ngh += 1
                    tgt[key] = comb(tgt.get(key, 0.0), p)
        # ---- hand-over edges: weight 0, no label
        for a, b in iface:
            key = (tuple(sorted((node[a], node[nm + b]))), 0, 0)
            base[key] = 0.5 - 1e-12
        self.mech = base
        self.hyper = hyper
        self.notes = dict(mechanisms=len(base), hyper=len(hyper), growth_hyper=ngh, nr=nr, nm=nm, ng=ng)
        # ---- lift and distances (as LiftGap2)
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
                a_, b_ = 4 * u + s_, 4 * v + (s_ ^ t)
                for x, y in ((a_, b_), (b_, a_)):
                    if w < wmin.get((x, y), INF):
                        wmin[(x, y)] = w
        rows = np.array([k[0] for k in wmin], dtype=np.int64)
        cols = np.array([k[1] for k in wmin], dtype=np.int64)
        data = np.array(list(wmin.values()))
        # zero weights are not stored by csr: use a tiny positive weight for the hand-over edges
        data = np.maximum(data, 1e-12)
        N = 4 * (nr + 1)
        Gm = csr_matrix((data, (rows, cols)), shape=(N, N))
        dist = dijkstra(Gm, directed=True, indices=4 * np.arange(nr + 1))
        dist = np.where(np.isfinite(dist), dist, INF)
        Dfull = dist.reshape(nr + 1, nr + 1, 4)
        self.Dp = np.ascontiguousarray(Dfull[:nr, :nr, :])
        self.DB = np.ascontiguousarray(Dfull[:nr, nr, :])
        self.Dmin = self.Dp.min(axis=2)
        self.DBmin = self.DB.min(axis=1)
        C = free.copy()
        for v in range(nr + 1):
            for s_ in range(1, 4):
                C[s_] = min(C[s_], Dfull[v, v, s_])
        C[0] = 0.0
        # hyperedge arrays (pass part only)
        H = sorted(hyper.items(), key=lambda kv: -kv[1])
        L = max([len(k[0]) for k, _ in H], default=1)
        self.Hdet = np.zeros((max(len(H), 1), L), dtype=np.int64)
        self.Hlen = np.zeros(max(len(H), 1), dtype=np.int64)
        self.Ht = np.zeros(max(len(H), 1), dtype=np.int64)
        self.Hw = np.full(max(len(H), 1), INF)
        for i, ((ds, o, l), p) in enumerate(H):
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            self.Hdet[i, :len(ds)] = ds
            self.Hlen[i] = len(ds)
            self.Ht[i] = 2 * o + l
            self.Hw[i] = math.log((1 - p) / p)
        if not H:
            self.Hw = self.Hw[:0]
        for i in range(len(self.Hw)):
            d = self.Hdet[i, :self.Hlen[i]].copy()
            if len(d) > maxn:
                continue
            G2 = _pair_dp(d, len(d), self.Dp, self.DB, C0)
            for s_ in range(1, 4):
                C[s_] = min(C[s_], self.Hw[i] + G2[s_ ^ self.Ht[i]])
        self.C = C
        # base-graph matching for the clusters (labels ignored, parallel mechanisms: the lightest)
        mt = pymatching.Matching()
        bw = {}
        for (ds, o, l), p in base.items():
            if not ds:
                continue
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            w = max(math.log((1 - p) / p), 0.0)
            k = ds if len(ds) == 2 else (ds[0], -1)
            if w < bw.get(k, INF):
                bw[k] = w
        for (u, v), w in bw.items():
            if v < 0:
                mt.add_boundary_edge(int(u), weight=w, merge_strategy='smallest-weight')
            else:
                mt.add_edge(int(u), int(v), weight=w, merge_strategy='smallest-weight')
        if mt.num_detectors < nr:
            # isolated nodes: give them a boundary edge of their lift distance (never used in practice)
            for u in range(mt.num_detectors, nr):
                mt.add_boundary_edge(u, weight=float(min(self.DBmin[u], 1e3)), merge_strategy='smallest-weight')
        self.mt = mt
        self.n_overflow = 0
        self.cache = {}
        self.stats = dict(clusters=0, max_cluster=0, merges=0)

    # ------------------------------------------------------------------ per shot
    def _dp(self, nodes):
        key = nodes.tobytes()
        r = self.cache.get(key)
        if r is None:
            r = _pair_dp(nodes, len(nodes), self.Dp, self.DB, C0)
            if len(self.cache) < 200000:
                self.cache[key] = r
        return r

    def _evaluate(self, idx, clusters, lam_obs):
        """Best weight per label class from per-cluster pairing programs, at most one pass hyperedge, free cycles."""
        Gs = [self._dp(c) for c in clusters]
        G = C0.copy()
        for g in Gs:
            G = conv(G, g)
        if len(self.Hw):
            best = G.copy()
            for h in range(len(self.Hw)):
                d = self.Hdet[h, :self.Hlen[h]]
                if not _touches(idx, d):
                    continue
                hit = set(d.tolist())
                touched = [k for k, c in enumerate(clusters) if hit & set(c.tolist())]
                union = np.sort(np.concatenate([clusters[k] for k in touched]))
                s2 = _xor_sorted(union, d)
                if len(s2) > self.maxn:
                    continue
                Gh = _pair_dp(s2, len(s2), self.Dp, self.DB, C0)
                t = self.Ht[h]
                Gh2 = np.array([Gh[s_ ^ t] + self.Hw[h] for s_ in range(4)])
                Gr = C0.copy()
                for k, g in enumerate(Gs):
                    if k not in touched:
                        Gr = conv(Gr, g)
                best = np.minimum(best, conv(Gr, Gh2))
            G = best
        Gc = G.copy()
        for s_ in range(4):
            for c_ in range(1, 4):
                v = G[s_ ^ c_] + self.C[c_]
                if v < Gc[s_]:
                    Gc[s_] = v
            for c_ in range(1, 4):
                for c2 in range(c_ + 1, 4):
                    v = G[s_ ^ c_ ^ c2] + self.C[c_] + self.C[c2]
                    if v < Gc[s_]:
                        Gc[s_] = v
        return Gc

    def weights(self, idx, lam_obs=0):
        """idx: sorted int64 array of fired regular nodes.  Returns (w0, w1) for O = 0, 1 at lambda = lam_obs."""
        n = len(idx)
        if n == 0:
            G = self.C.copy()
            return G[0 + lam_obs], G[2 + lam_obs]
        syn = np.zeros(self.mt.num_detectors, dtype=np.uint8)
        syn[idx] = 1
        pairs = self.mt.decode_to_matched_dets_array(syn)
        pos = {int(x): i for i, x in enumerate(idx)}
        parent = list(range(n))

        def find(i):
            while parent[i] != i:
                parent[i] = parent[parent[i]]
                i = parent[i]
            return i
        w = np.zeros(n)
        for u, v in pairs:
            u, v = int(u), int(v)
            if v < 0 or u < 0:
                x = u if u >= 0 else v
                w[pos[x]] = self.DBmin[x]
                continue
            d = self.Dmin[u, v]
            w[pos[u]] = d
            w[pos[v]] = d
            a, b = find(pos[u]), find(pos[v])
            if a != b:
                parent[a] = b
        slack = self.Dmin[np.ix_(idx, idx)] - w[:, None] - w[None, :]

        def merge(delta):
            ch = False
            ii, jj = np.nonzero(slack <= delta)
            for a, b in zip(ii, jj):
                ra, rb = find(a), find(b)
                if ra != rb:
                    parent[ra] = rb
                    ch = True
            return ch

        def clusters_now():
            roots = {}
            for i in range(n):
                roots.setdefault(find(i), []).append(i)
            return [np.ascontiguousarray(idx[np.array(m_, dtype=np.int64)]) for m_ in roots.values()]
        merge(0.0)
        cl = clusters_now()
        if max(len(c) for c in cl) > self.maxn:
            self.n_overflow += 1
            return 0.0, 0.0
        Gc = self._evaluate(idx, cl, lam_obs)
        # second round: merge every pair of clusters whose re-pairing could come within the other-class weight
        wmin = float(np.min(Gc))
        hi = max(Gc[0 + lam_obs], Gc[2 + lam_obs])
        delta = min(hi - wmin, self.dmax) if hi < INF else self.dmax
        if merge(delta):
            cl = clusters_now()
            if max(len(c) for c in cl) > self.maxn:
                self.n_overflow += 1
                return 0.0, 0.0
            Gc = self._evaluate(idx, cl, lam_obs)
            self.stats['merges'] += 1
        self.stats['clusters'] += len(cl)
        self.stats['max_cluster'] = max(self.stats['max_cluster'], max(len(c) for c in cl))
        return Gc[0 + lam_obs], Gc[2 + lam_obs]

    def decode(self, synd, lam_col=None):
        """synd: (S, nm + ng) rows over the mirror detectors then the growth detectors.  lambda is read from the
        mirror's lambda column (0 in accepted shots)."""
        synd = np.asarray(synd, dtype=np.uint8)
        S = synd.shape[0]
        X = synd[:, self.regs]
        lam = synd[:, self.lam].astype(int) if self.lam is not None else np.zeros(S, dtype=int)
        pred = np.zeros(S, dtype=np.uint8)
        gap = np.zeros(S)
        for i in range(S):
            idx = np.flatnonzero(X[i]).astype(np.int64)
            w0, w1 = self.weights(idx, int(lam[i]))
            pred[i] = 1 if w1 < w0 else 0
            lo, hi = min(w0, w1), max(w0, w1)
            if lo >= INF:
                gap[i] = 0.0
            elif hi >= INF:
                gap[i] = 999.0
            else:
                gap[i] = (hi - lo) * 10.0 / math.log(10.0)
        return pred, gap
