"""R3G_gapcap: the split decoder of A's zsplit_t.ZSplitT with a wider hand-over enumeration (decoder study round 3).

ZSplitT (and the production XSplit) enumerate every hand-over assignment J on R = {t: I_t = 1 or u_t = 1} only when
|R| <= 6; with |R| > 6 they keep J = u alone, and the class weights of such shots are upper bounds that can miss the
true hand-over.  SplitWide enumerates every assignment on R for |R| <= rfull (default 12) and, beyond, every J within
Hamming distance dmax (default 3) of u on R.  Everything else (growth weights, pass weights with transients, exact
skip, soft sums) is ZSplitT.decode unchanged.
"""
import itertools
import math
import os
import sys

import numpy as np

ACODE = next(p for p in ('@QCAT_ROOT@/studies/A_growth3/code', '@QCAT_ROOT@/studies/A_growth3/code') if os.path.isdir(p))
if ACODE not in sys.path:
    sys.path.insert(0, ACODE)
import zsplit_t  # noqa: E402
import xsplit  # noqa: E402,F401
from post.liftgap import INF  # noqa: E402,F401
from post.liftgap_t import gap_weights, soft_weights  # noqa: E402,F401

LN10 = math.log(10.0)


class SplitWide(zsplit_t.ZSplitT):
    def __init__(self, *a, rfull=12, dmax=3, **kw):
        super().__init__(*a, **kw)
        self.rfull = rfull
        self.dmax = dmax

    def decode(self, D, I, u, exs=None):
        """D: pass detector rows, I: joint growth detector rows (all G.dets), u: hand-over of IM.infer,
        exs: per-shot transient extras (TE.extras(D[i])), computed here when None."""
        m, IM, lg = self.m, self.IM, self.lg
        S = D.shape[0]
        K = IM.K
        if exs is None:
            exs = [self.TE.extras(D[i]) for i in range(S)]
        has_ex = np.array([len(e) > 0 for e in exs], dtype=bool)
        msyn = m.syndromes(D)
        if m.flag_cols:
            msyn[:, m.flag_cols] = 0
        gs = I[:, self.gsel].copy()
        iv = gs[:, IM.g_cols].copy()
        reps = np.zeros(S, dtype=np.int64)
        Rsets = []
        Jlists = []
        for i in range(S):
            R = np.flatnonzero(iv[i] | u[i])
            Js = []
            if len(R) <= self.rfull:
                for code in range(1 << len(R)):
                    J = u[i].copy()
                    J[R] = [(code >> b) & 1 for b in range(len(R))]
                    Js.append(J)
            else:
                # every hand-over within Hamming distance dmax of u on R
                for k in range(self.dmax + 1):
                    for sub in itertools.combinations(R.tolist(), k):
                        J = u[i].copy()
                        J[list(sub)] ^= 1
                        Js.append(J)
            if not Js:
                Js.append(u[i].copy())
            Rsets.append(R)
            Jlists.append(Js)
            reps[i] = len(Js)
        nv = int(reps.sum())
        shot_of = np.repeat(np.arange(S), reps)
        Jall = np.zeros((nv, K), dtype=np.uint8)
        pos = 0
        for i in range(S):
            for J in Jlists[i]:
                Jall[pos] = J
                pos += 1
        # growth weights per class (boundary trick, absolute weights)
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
        wg[:, 0] = np.where(sT == 0, w0, w1)
        wg[:, 1] = np.where(sT == 0, w1, w0)
        # pass rows
        Mrow = msyn[shot_of]
        Mrow[:, IM.final_cols] = iv[shot_of] ^ Jall
        Xp = Mrow[:, self.cols]
        if not self.lam_in:
            Xp = np.concatenate([Xp, np.zeros((nv, 1), dtype=np.uint8)], axis=1)
        Xp = np.ascontiguousarray(Xp)
        wp = np.full((nv, 2), INF)
        sp = np.zeros((nv, 2))
        over = np.zeros(nv, dtype=bool)
        is_u = np.all(Jall == u[shot_of], axis=1)
        exv = has_ex[shot_of]
        # (1) variants of shots with transient extras: every variant, gap_weights with the extras
        for v in np.flatnonzero(exv):
            i = shot_of[v]
            ex = exs[i]
            key_ex = id(ex)
            if len(np.flatnonzero(Xp[v, :lg.nr])) > lg.maxn:
                over[v] = True
                continue
            w0_, w1_, S0_, S1_ = self._w_extras(Xp[v], ex, key_ex)
            wp[v] = (w0_, w1_)
            sp[v] = (S0_, S1_)
        # (2) shots without extras: as the production XSplit (batch LiftGap2 weights, exact skip of variants)
        def evaluate(sel_rows):
            if not len(sel_rows):
                return
            Xu, inv = np.unique(np.ascontiguousarray(Xp[sel_rows]), axis=0, return_inverse=True)
            inv = np.asarray(inv).reshape(-1)
            wpu, overu = xsplit._batch_weights(Xu.astype(np.uint8), lg.nr, self.lam_in, lg.Dp, lg.DB, lg.C,
                                               lg.Hdet, lg.Hlen, lg.Ht, lg.Hw, lg.maxn)
            wp[sel_rows] = wpu[inv]
            over[sel_rows] = overu[inv]
            if self.soft:
                for k, v in enumerate(sel_rows):
                    if not over[v]:
                        sp[v] = self._w_extras(Xp[v], [], 0)[2:]
        ru = np.flatnonzero(is_u & ~exv)
        evaluate(ru)
        if self.soft:
            # soft sums need every variant (no skip)
            evaluate(np.flatnonzero(~is_u & ~exv))
        else:
            totu = np.empty((len(ru), 2))
            totu[:, 0] = np.minimum(wp[ru, 0] + wg[ru, 0], wp[ru, 1] + wg[ru, 1])
            totu[:, 1] = np.minimum(wp[ru, 0] + wg[ru, 1], wp[ru, 1] + wg[ru, 0])
            hi_u = np.full(S, INF)
            hi_u[shot_of[ru]] = totu.max(axis=1)
            rest = np.flatnonzero(~is_u & ~exv)
            if len(rest):
                _, wmp = self.mt.decode_batch(np.ascontiguousarray(Xp[rest, :lg.nr]), return_weights=True)
                lbound = np.asarray(wmp, float) + np.minimum(wg[rest, 0], wg[rest, 1])
                keep = rest[lbound < hi_u[shot_of[rest]] - 1e-9]
                evaluate(keep)
        tot = np.empty((nv, 2))
        tot[:, 0] = np.minimum(wp[:, 0] + wg[:, 0], wp[:, 1] + wg[:, 1])
        tot[:, 1] = np.minimum(wp[:, 0] + wg[:, 1], wp[:, 1] + wg[:, 0])
        W = np.full((S, 2), INF)
        np.minimum.at(W, shot_of, tot)
        Wu = np.full((S, 2), INF)
        np.minimum.at(Wu, shot_of[is_u], tot[is_u])
        ovu = np.zeros(S, dtype=bool)
        ovu[shot_of[is_u & over]] = True
        pred = (W[:, 1] < W[:, 0]).astype(np.uint8)
        lo, hi = W.min(axis=1), W.max(axis=1)
        gap = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
        gap[ovu] = 0.0
        predu = (Wu[:, 1] < Wu[:, 0]).astype(np.uint8)
        lou, hiu = Wu.min(axis=1), Wu.max(axis=1)
        gapu = np.where(lou >= INF / 2, 0.0, np.where(hiu >= INF / 2, 999.0, (hiu - lou) * 10.0 / LN10))
        gapu[ovu] = 0.0
        info = dict(nvar=reps, predu=predu, gapu=gapu, overflow=ovu, has_ex=has_ex, W=W, Wu=Wu)
        if self.soft:
            # odds relative to the lightest joint explanation of the shot (avoids underflow)
            ref = np.where(W.min(axis=1) < INF / 2, W.min(axis=1), 0.0)
            ex_ = np.clip(-(wg - ref[shot_of][:, None]), -700.0, 700.0)
            eg = np.where(wg < INF / 2, np.exp(ex_), 0.0)
            spf = np.where(np.isfinite(sp), sp, 0.0)
            s0 = spf[:, 0] * eg[:, 0] + spf[:, 1] * eg[:, 1]
            s1 = spf[:, 0] * eg[:, 1] + spf[:, 1] * eg[:, 0]
            # soft sums of the pass are absolute odds (vacuum = 1): scale by exp(ref) consistently -> relative
            Ssum = np.zeros((S, 2))
            np.add.at(Ssum[:, 0], shot_of, s0)
            np.add.at(Ssum[:, 1], shot_of, s1)
            totS = Ssum.sum(axis=1)
            pw = np.where(totS > 0, Ssum.min(axis=1) / np.where(totS > 0, totS, 1.0), 0.5)
            pw[ovu] = 0.5
            info['pw'] = pw
            info['predS'] = (Ssum[:, 1] > Ssum[:, 0]).astype(np.uint8)
        return pred, gap, info


