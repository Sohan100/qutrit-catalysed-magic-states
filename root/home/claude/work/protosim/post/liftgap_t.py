"""Z-sector decoding with the catalyst transients of post/transient.py (main session, 2026-10-04).

For every accepted shot the observed catalyst deviation pattern (set of (check key, slot) pairs) selects the transients
that can explain part of it.  Their posterior probability (Bayes with the empirical single-check deviation frequencies
f1, which are dominated by measurement-type faults) times the dephasing outcome weights gives extra mechanisms of the
outer Z sector: Z on the controls of the CC layers inside one or more segments.  LiftGap2 explanations then may use one
extra mechanism (plus the usual base walks and at most one global hyperedge), for the min-weight gap and for the soft
posterior.

    X = TransientExtras(pir_path, lgZ, mirror_Z, lam_soft)
    X.fit(D_accepted)                                # empirical f1 from the accepted shots
    ex = X.extras(D_row)                             # list of (dets, t, w, x) for one accepted shot
    w0, w1 = gap_weights(lgZ, s_row, ex); W0, W1 = soft_weights(lgZ, s_row, ex)
"""
import math
import os
import sys
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from post.liftgap import _min_with_H, _sum_with_H, _xor_sorted, INF  # noqa: E402
from post.transient import Transients, outcomes, cc_signatures  # noqa: E402
from post.softcat import CatalystSeries  # noqa: E402


class TransientExtras:
    def __init__(self, pir_path, lg, mirror, lam_soft, kappa=0.2, scale=1.0):
        self.tr = Transients(pir_path)
        self.T = self.tr.table()
        self.kappa = kappa
        self.scale = scale
        sigs, m2 = cc_signatures(pir_path, lam_soft)
        assert m2.circuit.num_detectors == mirror.circuit.num_detectors
        assert [tuple(x) for x in m2.det_src] == [tuple(x) for x in mirror.det_src]
        node = {int(d): i for i, d in enumerate(lg.regs)}
        drop = set(int(x) for x in getattr(mirror, 'flag_cols', []))
        self.cc_sig = []
        for dets, o in sigs:
            nodes = set()
            l = 0
            for d in dets:
                if d in drop:
                    continue
                if lg.lam is not None and d == lg.lam:
                    l ^= 1
                    continue
                if d in node:
                    nodes ^= {node[d]}
            self.cc_sig.append((frozenset(nodes), 2 * o + l))
        # PIR detector id -> (check key, slot)
        cs = CatalystSeries(pir_path)
        self.det_ks = {}
        for key, ds in cs.series.items():
            for s, d in enumerate(ds):
                self.det_ks[d] = (key, s)
        self.cat_dets = np.array(sorted(self.det_ks), dtype=np.int64)
        # transient patterns indexed by their elements
        self.by_elem = defaultdict(list)
        for pat in self.T:
            for e in pat:
                self.by_elem[e].append(pat)
        # outcome signatures per (pattern, segments)
        self.sig_cache = {}
        self.f1 = {}
        self.lg = lg

    def pattern(self, D_row):
        fired = self.cat_dets[D_row[self.cat_dets] != 0]
        return frozenset(self.det_ks[int(d)] for d in fired)

    def fit(self, D):
        """Empirical single (check, slot) deviation frequencies among the accepted shots D (rows: PIR detectors)."""
        n = D.shape[0]
        sub = D[:, self.cat_dets]
        cnt = sub.sum(axis=0)
        self.f1 = {self.det_ks[int(d)]: max(float(c), 0.5) / n for d, c in zip(self.cat_dets, cnt)}
        self.n_fit = n

    def _related(self, c, pat):
        qs = set(c[0][1])
        return any(qs & set(e[0][1]) for e in pat)

    def _outcome_sigs(self, segs):
        r = self.sig_cache.get(segs)
        if r is None:
            r = []
            for s, w in outcomes(segs):
                nodes = frozenset()
                t = 0
                for i in s:
                    nd, tt = self.cc_sig[i]
                    nodes = nodes ^ nd
                    t ^= tt
                r.append((nodes, t, w))
            self.sig_cache[segs] = r
        return r

    def extras(self, D_row, pat=None):
        """Extra mechanisms for one accepted shot: list of (dets int64 array, t label, w nats, x odds)."""
        if pat is None:
            pat = self.pattern(D_row)
        if not pat:
            return []
        cands = set()
        for e in pat:
            cands.update(self.by_elem.get(e, ()))
        acc = defaultdict(float)
        post_tot = 0.0
        items = []
        for ct in cands:
            miss = ct - pat               # transient elements not observed: masked
            if len(miss) > 1:
                continue
            post = 1.0
            for c in ct & pat:
                post /= self.f1.get(c, 0.5 / self.n_fit)
            for c in miss:
                post *= self.kappa if self._related(c, ct) else self.f1.get(c, 0.5 / self.n_fit)
            for c in pat - ct:
                if self._related(c, ct):
                    post *= self.kappa / self.f1.get(c, 0.5 / self.n_fit)
            for segs, p in self.T[ct].items():
                q = p * post * self.scale
                if q > 0:
                    items.append((segs, q))
                    post_tot += q
        if not items:
            return []
        norm = 0.95 / post_tot if post_tot > 0.95 else 1.0
        for segs, q in items:
            for nodes, t, w in self._outcome_sigs(segs):
                if not nodes and t == 0:
                    continue
                acc[(nodes, t)] += q * norm * w
        out = []
        for (nodes, t), p in acc.items():
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            out.append((np.array(sorted(nodes), dtype=np.int64), t, math.log((1 - p) / p), p / (1 - p)))
        return out


def gap_weights(lg, s_row, ex):
    idx = np.flatnonzero(s_row[:lg.nr]).astype(np.int64)
    lam_obs = int(s_row[lg.nr]) if len(s_row) > lg.nr else 0
    if len(idx) > lg.maxn:
        return 0.0, 0.0
    G = _min_with_H(idx, lg.Dp, lg.DB, lg.C, lg.Hdet, lg.Hlen, lg.Ht, lg.Hw, lg.maxn)
    best = G.copy()
    for d, t, w, x in ex:
        s2 = _xor_sorted(idx, d)
        if len(s2) > lg.maxn:
            continue
        G2 = _min_with_H(s2, lg.Dp, lg.DB, lg.C, lg.Hdet, lg.Hlen, lg.Ht, lg.Hw, lg.maxn)
        for s_ in range(4):
            v = w + G2[s_ ^ t]
            if v < best[s_]:
                best[s_] = v
    return best[0 + lam_obs], best[2 + lam_obs]


def soft_weights(lg, s_row, ex):
    if lg._soft is None:
        lg._soft_setup()
    idx = np.flatnonzero(s_row[:lg.nr]).astype(np.int64)
    lam_obs = int(s_row[lg.nr]) if len(s_row) > lg.nr else 0
    if len(idx) > lg.maxn:
        return 1.0, 1.0
    F = _sum_with_H(idx, lg.Gp, lg.GB, lg.Hdet, lg.Hlen, lg.Ht, lg.Hx, lg.maxn)
    tot = F.copy()
    for d, t, w, x in ex:
        s2 = _xor_sorted(idx, d)
        if len(s2) > lg.maxn:
            continue
        F2 = _sum_with_H(s2, lg.Gp, lg.GB, lg.Hdet, lg.Hlen, lg.Ht, lg.Hx, lg.maxn)
        for s_ in range(4):
            tot[s_] += x * F2[s_ ^ t]
    W = np.zeros(4)
    for s_ in range(4):
        for t in range(4):
            W[s_ ^ t] += tot[s_] * lg.vac[t]
    return W[0 + lam_obs], W[2 + lam_obs]


def decode_with_extras(lg, X, exs):
    """X: (S, nr+1) rows over regular nodes + lambda; exs: per shot extras.  Returns pred, gap_db, p_wrong."""
    S = X.shape[0]
    pred = np.zeros(S, dtype=np.uint8)
    gap = np.zeros(S)
    pw = np.zeros(S)
    cache = {}
    for i in range(S):
        ex = exs[i]
        key = (X[i].tobytes(), tuple((d.tobytes(), t, round(w, 6)) for d, t, w, x in ex))
        r = cache.get(key)
        if r is None:
            w0, w1 = gap_weights(lg, X[i], ex)
            W0, W1 = soft_weights(lg, X[i], ex)
            r = (w0, w1, W0, W1)
            cache[key] = r
        w0, w1, W0, W1 = r
        pred[i] = 1 if w1 < w0 else 0
        lo, hi = min(w0, w1), max(w0, w1)
        if lo >= INF:
            gap[i] = 0.0
        elif hi >= INF:
            gap[i] = 999.0
        else:
            gap[i] = (hi - lo) * 10.0 / math.log(10.0)
        tot = W0 + W1
        pw[i] = (min(W0, W1) / tot) if tot > 0 else 0.5
    return pred, gap, pw


def rows_for(lg, synd):
    cols = list(lg.regs) + ([lg.lam] if lg.lam is not None else [])
    X = np.asarray(synd, dtype=np.uint8)[:, cols]
    if lg.lam is None:
        X = np.concatenate([X, np.zeros((X.shape[0], 1), dtype=np.uint8)], axis=1)
    return X
