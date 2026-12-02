"""R10A2 copy (attribute flip1: the hand-over enumeration also takes every single flip of u outside R). Z-sector split decoder of the pass plus growth WITH the catalyst transients of the production pass decoder
(agent A_growth3, decoder study round 1).

Same split as the production X sector (xsplit.py of c25/growth3): the joint Z-sector graph is the pass mirror (with
its FINAL detectors F_t), the growth from a perfect patch (first-round detectors G_t) and a zero-weight hand-over edge
F_t -- G_t per S X-check t, only I_t = F_t xor G_t observed.  For a hand-over assignment J the problem splits exactly
into the pass with FINAL = I xor J and the growth with first-round values J, and

    W(c) = min over J, c1 xor c2 = c of  w_pass(c1 | I xor J) + w_growth(c2 | J).

The difference from production: w_pass is the LiftGap2 weight of the pass's Z mirror WITH the per-shot transient
mechanisms of post/liftgap_t.py (TransientExtras, the t60t model: Z on the controls of the CC layers inside catalyst
segments, at most one extra mechanism per explanation), so the joint decoder knows the catalyst transients that the
production pass decoder knows.  The production joint Z decoder (plain matching on the joint DEM) does not.

Optional soft output (soft=True): per class the summed odds
    S(c) = sum over J, c1 xor c2 = c of  Wsoft_pass(c1 | I xor J, extras) * exp(-w_growth(c2 | J)),
the LiftGap2 soft sums with the transients on the pass side (as the production pwZ) and the matching weight on the
growth side; pw = min(S0, S1) / (S0 + S1).

    ZS = ZSplitT(A, IM, gdec, gsel, oi, lgZ, TE)
    pred, gap_db, info = ZS.decode(D, I, u)
"""
import math
import os
import sys

import numpy as np

G3SRC = os.environ.get('G3SRC') or next(p for p in ('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src',
                                                    '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src') if os.path.isdir(p))
if G3SRC not in sys.path:
    sys.path.insert(0, G3SRC)
import xsplit  # noqa: E402
from post.liftgap import INF  # noqa: E402
from post.liftgap_t import gap_weights, soft_weights  # noqa: E402

LN10 = math.log(10.0)


class ZSplitT(xsplit.XSplit):
    def __init__(self, A, IM, gdec, gsel, oi, lgZ, TE, rmax=6, soft=False, sector='Z'):
        super().__init__(A, IM, gdec, gsel, oi, rmax=rmax, mode='all', rset='defects', sector=sector, lg=lgZ)
        self.TE = TE
        self.soft = soft
        self.wcache = {}

    def _w_extras(self, row, ex, key_ex):
        key = (row.tobytes(), key_ex)
        r = self.wcache.get(key)
        if r is None:
            w0, w1 = gap_weights(self.lg, row, ex)
            if self.soft:
                S0, S1 = soft_weights(self.lg, row, ex)
            else:
                S0 = S1 = 0.0
            r = (w0, w1, S0, S1)
            if len(self.wcache) < 400000:
                self.wcache[key] = r
        return r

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
        flip1 = bool(getattr(self, 'flip1', False))     # R10A2: also every single flip of u outside R
        flipD = bool(getattr(self, 'flipD', False))     # R10A2: also u xor (checks of one S data qubit), weight >= 2
        if flipD and getattr(self, '_dcols', None) is None:
            H = np.array(self.oi.HZ if self.IM.typ == 'Z' else self.oi.HX, dtype=np.uint8)
            assert H.shape[0] == K, (H.shape, K)
            self._dcols = [np.flatnonzero(H[:, q]) for q in range(H.shape[1]) if H[:, q].sum() >= 2]
        nD = len(self._dcols) if flipD else 0
        for i in range(S):
            R = np.flatnonzero(iv[i] | u[i])
            if len(R) > self.rmax:
                R = np.zeros(0, dtype=np.int64)
            Rsets.append(R)
            reps[i] = (1 << len(R)) + (K - len(R) if flip1 else 0) + nD
        nv = int(reps.sum())
        shot_of = np.repeat(np.arange(S), reps)
        Jall = np.zeros((nv, K), dtype=np.uint8)
        pos = 0
        for i in range(S):
            R = Rsets[i]
            base = u[i]
            if len(R) == 0:
                Jall[pos] = base
                pos += 1
            else:
                for code in range(1 << len(R)):
                    J = base.copy()
                    J[R] = [(code >> b) & 1 for b in range(len(R))]
                    Jall[pos] = J
                    pos += 1
            if flip1:
                inR = set(int(x) for x in R)
                for t in range(K):
                    if t in inR:
                        continue
                    J = base.copy()
                    J[t] ^= 1
                    Jall[pos] = J
                    pos += 1
            if flipD:
                for cols in self._dcols:
                    J = base.copy()
                    J[cols] ^= 1
                    Jall[pos] = J
                    pos += 1
        assert pos == nv, (pos, nv)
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


def decode_gap_w(m, synd):
    """post/mirror.decode_gap returning the class weights too: (pred, gap_db, W (S, 2) nats per observable class)."""
    from post.mirror import _swap_candidates
    synd = np.asarray(synd, dtype=np.uint8)
    S = synd.shape[0]
    X = np.zeros((S, m.gap_nd + 1), dtype=np.uint8)
    X[:, :m.gap_nd] = synd
    _, w0 = m.gap_decoder.decode_batch(X, return_weights=True)
    X1 = X.copy()
    X1[:, m.gap_nd] = 1
    _, w1 = m.gap_decoder.decode_batch(X1, return_weights=True)
    w0 = np.asarray(w0, dtype=float)
    w1 = np.asarray(w1, dtype=float)
    sT = ((synd.astype(np.int64) @ m.gap_T.astype(np.int64)) % 2).astype(np.uint8)
    if getattr(m, 'gap_twins', None):
        bw = np.zeros((S, 2))
        for i in range(S):
            best = {}
            for Xr, wv, k in ((X[i], w0[i], 0), (X1[i], w1[i], 1)):
                oc = int(k ^ sT[i])
                for cl, val in _swap_candidates(m, Xr, wv, oc).items():
                    if val < best.get(cl, float('inf')):
                        best[cl] = val
            bw[i, 0] = best.get(0, float('inf'))
            bw[i, 1] = best.get(1, float('inf'))
        pred = (bw[:, 1] < bw[:, 0]).astype(np.uint8)
        gap = np.abs(bw[:, 1] - bw[:, 0]) * 10.0 / LN10
        return pred, gap, bw
    W = np.empty((S, 2))
    W[:, 0] = np.where(sT == 0, w0, w1)
    W[:, 1] = np.where(sT == 0, w1, w0)
    pred = (w1 < w0).astype(np.uint8) ^ sT
    gap = np.abs(w1 - w0) * 10.0 / LN10
    return pred, gap, W
