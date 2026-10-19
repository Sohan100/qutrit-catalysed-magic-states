"""X-sector joint decoder of the pass plus growth (agent G3): split decoding with the hand-over values enumerated.

The joint X-sector decoding graph is the split graph of interface.py: the production mirror of the pass (with its
FINAL detectors F_t), the growth from a perfect patch (first-round detectors G_t) and a zero-weight edge F_t -- G_t
per S Z check t.  Only I_t = F_t xor G_t is observed.  For a fixed hand-over assignment J (J_t = G_t) the problem
splits exactly into the pass with FINAL = I xor J, decoded by the production LiftGap2 (exact minimum weight per class
on the 4-sheet lift, labels O and lambda: post/liftgap.py, needed because the pass's X observable is time
dependent), and the growth with first-round values J, decoded by matching with the boundary trick (minimum weight
per class, as the v9 escape stage).  The joint weight of class c is

    W(c) = min over J, c1 xor c2 = c of  w_pass(c1 | I xor J) + w_growth(c2 | J).

We minimize over every J that agrees with the matching hand-over u of interface.py outside R = {t : I_t = 1 or
u_t = 1} (all 2^|R| assignments on R, |R| <= rmax, else only J = u).  The decision is the lighter class and the gap
is |W(1) - W(0)|.  Assignments outside this set need a defect on both sides of the same check (a chain through the
hand-over point that leaves I_t = 0), which costs two faults more than the variants we keep.

    XS = XSplit(A, IM, gdec, gsel, oi)          # A: SoftAnalyzer (its X mirror and LiftGap2), IM: InterfaceMatcher
    pred, gap_db, info = XS.decode(D, I, u)     # D: pass detector rows, I: joint growth detector rows (all G.dets),
                                                # u: hand-over of IM.infer
"""
import math

import numpy as np

import numba

import common  # noqa: F401
from post.liftgap import INF, _min_with_H

LN10 = math.log(10.0)


@numba.njit(cache=False)
def _batch_weights(Xp, nr, has_lam, Dp, DB, C, Hdet, Hlen, Ht, Hw, maxn):
    """LiftGap2.weights for every row of Xp (regular nodes, then lambda): (w0, w1) and an overflow flag."""
    nv = Xp.shape[0]
    out = np.empty((nv, 2))
    over = np.zeros(nv, dtype=np.bool_)
    buf = np.empty(nr, dtype=np.int64)
    for v in range(nv):
        k = 0
        for j in range(nr):
            if Xp[v, j] != 0:
                buf[k] = j
                k += 1
        lam = 0
        if has_lam:
            lam = Xp[v, nr]
        if k > maxn:
            over[v] = True
            out[v, 0] = INF
            out[v, 1] = INF
            continue
        idx = buf[:k].copy()
        G = _min_with_H(idx, Dp, DB, C, Hdet, Hlen, Ht, Hw, maxn)
        out[v, 0] = G[0 + lam]
        out[v, 1] = G[2 + lam]
    return out, over


class XSplit:
    def __init__(self, A, IM, gdec, gsel, oi, rmax=6, mode='single', rset='defects', sector='X', lg=None):
        self.A = A
        self.m = A.m[sector]
        self.lg = lg if lg is not None else self.m.ilp
        assert self.lg is not None and hasattr(self.lg, 'Dp'), 'needs a LiftGap2 of the sector'
        self.IM = IM
        self.gdec = gdec
        self.gsel = np.asarray(gsel, dtype=np.int64)
        self.oi = oi
        self.rmax = rmax
        self.mode = mode          # 'single': u and every u xor e_t, t in R; 'all': every assignment on R
        self.rset = rset          # 'defects': R = {t : I_t = 1 or u_t = 1}; 'all': every S check
        self.cols = list(self.lg.regs) + ([self.lg.lam] if self.lg.lam is not None else [])
        self.lam_in = self.lg.lam is not None
        self.cache = {}
        self.mt = self._pass_matching()
        self.stats = dict(variants=0, evaluated=0)
        self.toggle = None

    def setup_toggles(self, gcirc):
        """Per S check t, the cheapest way to toggle the hand-over edge t without touching the other defects: a path
        from F_t to the pass's boundary (lift distance of LiftGap2, lambda label 0) plus a path from G_t to the
        growth's boundary (lift distance on the growth graph), per total observable label."""
        import jlift
        JG = jlift.JLift(gcirc=gcirc)
        lg = self.lg
        node_p = {int(d): i for i, d in enumerate(lg.regs)}
        cost = np.full((self.IM.K, 2), INF)
        for k in range(self.IM.K):
            a = node_p[int(self.IM.final_cols[k])]
            b = int(self.IM.g_cols[k])
            for o1 in range(2):
                for o2 in range(2):
                    v = lg.DB[a, 2 * o1] + JG.DB[b, 2 * o2]
                    if v < cost[k, o1 ^ o2]:
                        cost[k, o1 ^ o2] = v
        self.toggle = cost
        return cost

    def _pass_matching(self):
        """Matching graph of the pass's lift mechanisms with labels ignored, and every hyperedge of LiftGap2 split
        into graphlike pieces whose weights add up to the hyperedge's weight.  Its minimum weight is a lower bound of
        the LiftGap2 weight of every label class (used to skip hand-over variants exactly)."""
        import pymatching
        lg = self.lg
        mt = pymatching.Matching()
        best = {}

        def add(key, w):
            if w < best.get(key, INF):
                best[key] = w
        for (ds, o, l), p in lg.mech.items():
            if not ds:
                continue
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            add(ds if len(ds) == 2 else (ds[0], -1), max(math.log((1 - p) / p), 0.0))
        for h in range(len(lg.Hw)):
            d = [int(x) for x in lg.Hdet[h, :lg.Hlen[h]]]
            pieces = [tuple(d[i:i + 2]) for i in range(0, len(d), 2)]
            w = lg.Hw[h] / len(pieces)
            for pc in pieces:
                add(tuple(sorted(pc)) if len(pc) == 2 else (pc[0], -1), w)
        for (u, v), w in best.items():
            if v < 0:
                mt.add_boundary_edge(int(u), weight=w, merge_strategy='smallest-weight')
            else:
                mt.add_edge(int(u), int(v), weight=w, merge_strategy='smallest-weight')
        for u in range(mt.num_detectors, lg.nr):
            mt.add_boundary_edge(u, weight=1e3, merge_strategy='smallest-weight')
        return mt

    def _pass_w(self, row):
        key = row.tobytes()
        r = self.cache.get(key)
        if r is None:
            r = self.lg.weights(row)
            if len(self.cache) < 500000:
                self.cache[key] = r
        return r

    def decode(self, D, I, u):
        m, IM = self.m, self.IM
        S = D.shape[0]
        K = IM.K
        msyn = m.syndromes(D)
        if m.flag_cols:
            msyn[:, m.flag_cols] = 0
        gs = I[:, self.gsel].copy()
        iv = gs[:, IM.g_cols].copy()                  # I_t
        # variant list per shot
        reps = np.zeros(S, dtype=np.int64)
        Rsets = []
        for i in range(S):
            R = np.arange(K) if self.rset == 'all' else np.flatnonzero(iv[i] | u[i])
            if self.mode == 'all' and len(R) > self.rmax:
                R = np.zeros(0, dtype=np.int64)
            Rsets.append(R)
            reps[i] = (1 << len(R)) if self.mode == 'all' else (1 + len(R))
        nv = int(reps.sum())
        shot_of = np.repeat(np.arange(S), reps)
        Jall = np.zeros((nv, K), dtype=np.uint8)
        pos = 0
        for i in range(S):
            R = Rsets[i]
            base = u[i]
            if self.mode == 'single':
                Jall[pos:pos + 1 + len(R)] = base
                Jall[pos + 1 + np.arange(len(R)), R] ^= 1
                pos += 1 + len(R)
                continue
            if len(R) == 0:
                Jall[pos] = base
                pos += 1
                continue
            for code in range(1 << len(R)):
                J = base.copy()
                J[R] = [(code >> b) & 1 for b in range(len(R))]
                Jall[pos] = J
                pos += 1
        # growth weights per class (boundary trick of post/mirror.decode_gap, absolute weights)
        G = gs[shot_of]
        G[:, IM.g_cols] = Jall
        gd = self.gdec
        X = np.zeros((nv, gd.gap_nd + 1), dtype=np.uint8)
        X[:, :gd.gap_nd] = G
        _, w0 = gd.gap_decoder.decode_batch(X, return_weights=True)
        X[:, gd.gap_nd] = 1
        _, w1 = gd.gap_decoder.decode_batch(X, return_weights=True)
        sT = ((G.astype(np.int64) @ gd.gap_T.astype(np.int64)) % 2).astype(np.uint8)
        wg = np.empty((nv, 2))
        wg[:, 0] = np.where(sT == 0, w0, w1)       # O-class 0
        wg[:, 1] = np.where(sT == 0, w1, w0)       # O-class 1
        # pass weights per class (LiftGap2, exact on the lift)
        Mrow = msyn[shot_of]
        Mrow[:, IM.final_cols] = iv[shot_of] ^ Jall
        Xp = Mrow[:, self.cols]
        if not self.lam_in:
            Xp = np.concatenate([Xp, np.zeros((nv, 1), dtype=np.uint8)], axis=1)
        lg = self.lg
        is_u = np.all(Jall == u[shot_of], axis=1)
        wp = np.full((nv, 2), INF)
        over = np.zeros(nv, dtype=bool)

        def evaluate(sel_rows):
            if not len(sel_rows):
                return
            Xu, inv = np.unique(np.ascontiguousarray(Xp[sel_rows]), axis=0, return_inverse=True)
            inv = np.asarray(inv).reshape(-1)
            wpu, overu = _batch_weights(Xu.astype(np.uint8), lg.nr, self.lam_in, lg.Dp, lg.DB, lg.C, lg.Hdet,
                                        lg.Hlen, lg.Ht, lg.Hw, lg.maxn)
            wp[sel_rows] = wpu[inv]
            over[sel_rows] = overu[inv]
        ru = np.flatnonzero(is_u)
        evaluate(ru)
        # exact skip: a variant whose label-free minimum weight (pass matching + growth matching) is not below the
        # heavier class of the matching hand-over cannot lower either class weight
        totu = np.empty((len(ru), 2))
        totu[:, 0] = np.minimum(wp[ru, 0] + wg[ru, 0], wp[ru, 1] + wg[ru, 1])
        totu[:, 1] = np.minimum(wp[ru, 0] + wg[ru, 1], wp[ru, 1] + wg[ru, 0])
        hi_u = np.full(S, INF)
        hi_u[shot_of[ru]] = totu.max(axis=1)
        rest = np.flatnonzero(~is_u)
        if len(rest):
            _, wmp = self.mt.decode_batch(np.ascontiguousarray(Xp[rest, :lg.nr]), return_weights=True)
            lbound = np.asarray(wmp, float) + np.minimum(wg[rest, 0], wg[rest, 1])
            keep = rest[lbound < hi_u[shot_of[rest]] - 1e-9]
            evaluate(keep)
            self.stats['evaluated'] += int(len(keep))
        self.stats['variants'] += int(nv)
        # combine per shot
        tot = np.empty((nv, 2))
        tot[:, 0] = np.minimum(wp[:, 0] + wg[:, 0], wp[:, 1] + wg[:, 1])
        tot[:, 1] = np.minimum(wp[:, 0] + wg[:, 1], wp[:, 1] + wg[:, 0])
        W = np.full((S, 2), INF)
        np.minimum.at(W, shot_of, tot)
        # the matching hand-over itself (J = u) for reference
        Wu = np.full((S, 2), INF)
        np.minimum.at(Wu, shot_of[is_u], tot[is_u])
        ovu = np.zeros(S, dtype=bool)
        ovu[shot_of[is_u & over]] = True
        if self.toggle is not None:
            # a valid joint solution of every class: the best solution of either class plus one hand-over toggle
            dmin = self.toggle.min(axis=0)          # [no label change, label change]
            Wt = np.empty_like(W)
            Wt[:, 0] = np.minimum(W[:, 0] + dmin[0], W[:, 1] + dmin[1])
            Wt[:, 1] = np.minimum(W[:, 1] + dmin[0], W[:, 0] + dmin[1])
            W = np.minimum(W, Wt)
        pred = (W[:, 1] < W[:, 0]).astype(np.uint8)
        lo, hi = W.min(axis=1), W.max(axis=1)
        gap = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
        gap[ovu] = 0.0                                    # the pass part overflows at the matching hand-over
        predu = (Wu[:, 1] < Wu[:, 0]).astype(np.uint8)
        lou, hiu = Wu.min(axis=1), Wu.max(axis=1)
        gapu = np.where(lou >= INF / 2, 0.0, np.where(hiu >= INF / 2, 999.0, (hiu - lou) * 10.0 / LN10))
        gapu[ovu] = 0.0
        # which variant gives each shot's class weights (Hamming distance of J from u), for diagnostics
        dist = (Jall != u[shot_of]).sum(axis=1)
        dW = np.full((S, 2), -1, dtype=np.int64)
        for c in range(2):
            hit = tot[:, c] <= W[shot_of, c] + 1e-9
            np.maximum.at(dW[:, c], shot_of[hit], -dist[hit])      # smallest distance achieving the minimum
        info = dict(nvar=reps, predu=predu, gapu=gapu, overflow=ovu, dist_best=-dW)
        return pred, gap, info
