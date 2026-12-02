"""[copy of c25/growth3/src/jhyb.py by agent A_growth3: decode also returns the class weights W in info]
Joint X-sector decoder of the pass plus growth (agent G3): exact lift program around the pass, matching for the
rest of the growth.

Graph: the split graph of interface.py (production mirror of the pass, growth from a perfect patch, one zero-weight
hand-over edge per S check), with the labels of LiftGap2 (O and lambda) on the 4-sheet lift (jlift.JLift builds it
and its all-pairs distances).  Per shot:
  1. minimum-weight matching on the joint graph (labels ignored) pairs the fired detectors;
  2. the pass cluster C = every fired detector of the pass, every fired growth detector matched to one of them, and
     every fired growth detector whose matched path runs through the pass (shorter on the joint graph than on the
     growth alone); then every growth detector b with D(a, b) <= w(a) + w(b) + delta for some a in C, together with
     its matched partner, where w = the weight of each one's matched path and delta = the current complementary
     gap (two rounds, capped at dmax nats);
  3. C is solved exactly by the pairing program of LiftGap2 on the joint lift (paths may use the growth and the
     hand-over edges, at most one hyperedge of the pass), giving the best weight per label class;
  4. the other fired growth detectors are solved by matching with the boundary trick on the growth graph (exact
     minimum weight per class there: the growth's observable is a boundary observable), as the v9 escape stage;
  5. W(c) = min over c1 xor c2 = c of the two parts, plus the free cycles of the joint lift; decision = lighter class,
     gap = |W(1) - W(0)| at lambda = 0.
Explanations left out are those that re-pair a detector of C with a growth detector outside C; by the merge rule
they cost more than the best explanation plus the gap.

    H = JHyb(mirror, gcirc, iface, gdec, drop_dets, constraint_dets)
    pred, gap_db, info = H.decode(msyn, gsyn)   # msyn: mirror syndromes with FINAL := I; gsyn: growth syndromes (all
                                                # growth detectors of the sector, standalone order) with the
                                                # first-round columns of the S checks set to 0
"""
import math

import numpy as np

import common  # noqa: F401
import jlift
from post.liftgap import _pair_dp, _xor_sorted, _touches, INF

LN10 = math.log(10.0)
C0 = jlift.C0
conv = jlift.conv


class JHyb:
    def __init__(self, mirror, gcirc, iface, gdec, drop_dets=(), constraint_dets=None, maxn=18, dmax=40.0,
                 pull='none'):
        self.J = jlift.JLift(mirror=mirror, gcirc=gcirc, iface=iface, drop_dets=drop_dets,
                             constraint_dets=constraint_dets, maxn=maxn, dmax=dmax)
        self.JG = jlift.JLift(gcirc=gcirc)            # growth alone: distances for the "path through the pass" test
        self.gdec = gdec
        self.maxn = maxn
        self.dmax = dmax
        self.pull = pull            # 'none' or 'gap' (second round: growth detectors within the gap join the cluster)
        J = self.J
        self.nrp = J.nr - J.ng                          # pass regular nodes come first
        self.is_pass = np.zeros(J.nr, dtype=bool)
        self.is_pass[:self.nrp] = True
        self.stats = dict(shots=0, overflow=0, pulled=0, cluster_max=0)

    def _dp_cluster(self, nodes, idx_all):
        """Best weight per label of the cluster (pairing program on the joint lift, one pass hyperedge allowed)."""
        J = self.J
        G = _pair_dp(nodes, len(nodes), J.Dp, J.DB, C0)
        if len(J.Hw):
            best = G.copy()
            for h in range(len(J.Hw)):
                d = J.Hdet[h, :J.Hlen[h]]
                if not _touches(nodes, d):
                    continue
                s2 = _xor_sorted(nodes, d)
                if len(s2) > self.maxn:
                    continue
                Gh = _pair_dp(s2, len(s2), J.Dp, J.DB, C0)
                t = J.Ht[h]
                for s_ in range(4):
                    v = Gh[s_ ^ t] + J.Hw[h]
                    if v < best[s_]:
                        best[s_] = v
            G = best
        return G

    def _rest_weights(self, rows):
        """Growth-alone class weights (O = 0, 1) of growth syndrome rows, by the boundary trick."""
        gd = self.gdec
        S = rows.shape[0]
        if S == 0:
            return np.zeros((0, 2))
        X = np.zeros((S, gd.gap_nd + 1), dtype=np.uint8)
        X[:, :gd.gap_nd] = rows
        _, w0 = gd.gap_decoder.decode_batch(X, return_weights=True)
        X[:, gd.gap_nd] = 1
        _, w1 = gd.gap_decoder.decode_batch(X, return_weights=True)
        sT = ((rows.astype(np.int64) @ gd.gap_T.astype(np.int64)) % 2).astype(np.uint8)
        out = np.empty((S, 2))
        out[:, 0] = np.where(sT == 0, w0, w1)
        out[:, 1] = np.where(sT == 0, w1, w0)
        return out

    def _combine(self, GP, wr, lam):
        J = self.J
        G = np.full(4, INF)
        for s_ in range(4):
            for c2 in range(2):
                v = GP[s_ ^ (2 * c2)] + wr[c2]
                if v < G[s_]:
                    G[s_] = v
        Gc = G.copy()
        for s_ in range(4):
            for c_ in range(1, 4):
                v = G[s_ ^ c_] + J.C[c_]
                if v < Gc[s_]:
                    Gc[s_] = v
            for c_ in range(1, 4):
                for c2 in range(c_ + 1, 4):
                    v = G[s_ ^ c_ ^ c2] + J.C[c_] + J.C[c2]
                    if v < Gc[s_]:
                        Gc[s_] = v
        return Gc[0 + lam], Gc[2 + lam], float(np.min(Gc))

    def decode(self, msyn, gsyn):
        J = self.J
        S = msyn.shape[0]
        nm, ng = J.nm, J.ng
        full = np.zeros((S, nm + ng), dtype=np.uint8)
        full[:, :nm] = msyn
        full[:, nm:] = gsyn
        X = full[:, J.regs]
        lam = full[:, J.lam].astype(int) if J.lam is not None else np.zeros(S, dtype=int)
        nrp = self.nrp
        # per shot: pass cluster and growth rest (first round), rest weights in one batch per round
        clus = []
        rest_rows = np.zeros((S, ng), dtype=np.uint8)
        aux = []
        for i in range(S):
            idx = np.flatnonzero(X[i]).astype(np.int64)
            n = len(idx)
            if n == 0:
                clus.append(np.zeros(0, dtype=np.int64))
                aux.append(None)
                continue
            syn = np.zeros(J.mt.num_detectors, dtype=np.uint8)
            syn[idx] = 1
            pairs = J.mt.decode_to_matched_dets_array(syn)
            pos = {int(x): k for k, x in enumerate(idx)}
            w = np.zeros(n)
            partner = -np.ones(n, dtype=np.int64)
            inC = self.is_pass[idx].copy()
            for u, v in pairs:
                u, v = int(u), int(v)
                if u < 0 or v < 0:
                    x = u if u >= 0 else v
                    k = pos[x]
                    w[k] = J.DBmin[x]
                    # growth detector whose boundary path is shorter through the pass
                    if x >= nrp and J.DBmin[x] < self.JG.DBmin[x - nrp] - 1e-9:
                        inC[k] = True
                    continue
                a, b = pos[u], pos[v]
                d = J.Dmin[u, v]
                w[a] = w[b] = d
                partner[a], partner[b] = b, a
                if u >= nrp and v >= nrp and d < self.JG.Dmin[u - nrp, v - nrp] - 1e-9:
                    inC[a] = inC[b] = True
            # partners of cluster members join
            for k in np.flatnonzero(inC):
                if partner[k] >= 0:
                    inC[partner[k]] = True
            aux.append((idx, w, partner))
            clus.append(inC)
            rr = np.zeros(ng, dtype=np.uint8)
            rest = idx[~inC]
            rr[rest - nrp] = 1
            rest_rows[i] = rr
        wr = self._rest_weights(rest_rows)
        pred = np.zeros(S, dtype=np.uint8)
        gap = np.zeros(S)
        second = []
        res = [None] * S
        for i in range(S):
            if aux[i] is None:
                w0, w1, wmin = self._combine(C0, wr[i], int(lam[i]))
                res[i] = (w0, w1)
                continue
            idx, w, partner = aux[i]
            inC = clus[i]
            nodes = np.ascontiguousarray(idx[inC])
            if len(nodes) > self.maxn:
                res[i] = None
                self.stats['overflow'] += 1
                continue
            GP = self._dp_cluster(nodes, idx) if len(nodes) else C0.copy()
            w0, w1, wmin = self._combine(GP, wr[i], int(lam[i]))
            res[i] = (w0, w1)
            # second round: pull in growth detectors that could re-pair with the cluster within the gap
            hi = max(w0, w1)
            delta = min(hi - wmin, self.dmax) if hi < INF else self.dmax
            out_ = np.flatnonzero(~inC)
            if self.pull == 'gap' and len(out_) and len(nodes):
                Dsub = J.Dmin[np.ix_(nodes, idx[out_])]
                slack = Dsub - w[inC][:, None] - w[out_][None, :]
                hit = out_[np.any(slack <= delta, axis=0)]
                if len(hit):
                    inC2 = inC.copy()
                    inC2[hit] = True
                    for k in hit:
                        if partner[k] >= 0:
                            inC2[partner[k]] = True
                    second.append((i, inC2))
        if second:
            rows2 = np.zeros((len(second), ng), dtype=np.uint8)
            for k, (i, inC2) in enumerate(second):
                idx = aux[i][0]
                rows2[k, idx[~inC2] - nrp] = 1
            wr2 = self._rest_weights(rows2)
            for k, (i, inC2) in enumerate(second):
                idx = aux[i][0]
                nodes = np.ascontiguousarray(idx[inC2])
                self.stats['pulled'] += int(inC2.sum() - clus[i].sum())
                if len(nodes) > self.maxn:
                    res[i] = None
                    self.stats['overflow'] += 1
                    continue
                GP = self._dp_cluster(nodes, idx)
                w0, w1, _ = self._combine(GP, wr2[k], int(lam[i]))
                res[i] = (w0, w1)
                self.stats['cluster_max'] = max(self.stats['cluster_max'], len(nodes))
        for i in range(S):
            if res[i] is None:
                pred[i] = 0
                gap[i] = 0.0
                continue
            w0, w1 = res[i]
            pred[i] = 1 if w1 < w0 else 0
            lo, hi = min(w0, w1), max(w0, w1)
            gap[i] = 0.0 if lo >= INF else (999.0 if hi >= INF else (hi - lo) * 10.0 / LN10)
        self.stats['shots'] += S
        W = np.array([(r[0], r[1]) if r is not None else (INF, INF) for r in res], dtype=float).reshape(S, 2)
        return pred, gap, dict(overflow=np.array([r is None for r in res]), W=W)
