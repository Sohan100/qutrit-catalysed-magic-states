"""Table-assisted local search over the multi-round mechanisms of a sliced decoding problem (set 2, BB codes).

For a set T of multi-round mechanisms the lightest completion by single-round mechanisms is exact: round r is left
with the footprint res_r = D_r xor (parts of T in round r), the single-round table M_r gives its minimum weight for
every label, and a min-plus convolution over the rounds' labels picks the cheapest label split with the required total
label.  The search flips one or two multi-round mechanisms at a time, from several starting sets, until no flip
lowers the weight of the requested class.  It finds wrong-class configurations that need multi-round mechanisms on
unfired checks (measurement errors and hook errors), which the candidate rule of the slice decoder cannot reach.

    t = TALS(slice_decoder)
    w, T = t.search(srow, cls, starts)       # starts: lists of mechanism indices (any type; singles are ignored)
"""
import numpy as np

SH = 24
MASK = (1 << SH) - 1
BIG = 1e30


class TALS:
    def __init__(self, sd, pair_moves=True):
        self.sd = sd
        self.R = sd.R
        self.nlab = sd.nlab
        self.lam = sd.lam
        js = [j for j, info in enumerate(sd.mech_info) if info[0] == 't']
        self.js = np.array(js, dtype=np.int64)
        self.pos = {int(j): i for i, j in enumerate(js)}
        n = len(js)
        R = self.R
        self.fp = np.zeros((n, R), dtype=np.int64)
        self.lab = np.zeros(n, dtype=np.int64)
        for i, j in enumerate(js):
            _, r0, a, bc, l = sd.mech_info[j]
            self.fp[i, r0] ^= a
            if r0 + 1 < R:
                self.fp[i, r0 + 1] ^= bc & MASK
            if r0 + 2 < R:
                self.fp[i, r0 + 2] ^= bc >> SH
            self.lab[i] = l
        self.wt = np.asarray(sd.w, dtype=np.float64)[self.js]
        self.M = [m.astype(np.float64) for m in sd.M]
        self.pair_moves = pair_moves

    def _label_min(self, V, target):
        """V: (..., R, nlab) per-round minimum weights by label -> (...,) min over label splits with xor = target."""
        nl = self.nlab
        acc = V[..., 0, :]
        for r in range(1, self.R):
            v = V[..., r, :]
            new = np.full(acc.shape, BIG)
            for a in range(nl):
                for b in range(nl):
                    np.minimum(new[..., a ^ b], acc[..., a] + v[..., b], out=new[..., a ^ b])
            acc = new
        return np.take_along_axis(acc, np.asarray(target)[..., None], axis=-1)[..., 0] if np.ndim(target) else acc[..., target]

    def _lookup(self, res):
        """res: (..., R) footprints -> (..., R, nlab) table minima."""
        nl = self.nlab
        out = np.empty(res.shape + (nl,))
        for r in range(self.R):
            base = res[..., r] * nl
            for l in range(nl):
                out[..., r, l] = self.M[r][base + l]
        return out

    def search(self, srow, cls, starts, max_iter=60):
        sd = self.sd
        R, nl = self.R, self.nlab
        D = np.zeros(R, dtype=np.int64)
        for r in range(R):
            v = 0
            for b, row in enumerate(sd.rows_of[r]):
                if srow[row]:
                    v |= 1 << b
            D[r] = v
        lam_obs = int(srow[self.lam]) if self.lam is not None else 0
        tgt_total = (2 * cls + lam_obs) if self.lam is not None else cls
        best_w, best_T = BIG, None
        n = len(self.js)
        for st in starts:
            sel = np.zeros(n, dtype=bool)
            for j in st:
                i = self.pos.get(int(j))
                if i is not None:
                    sel[i] ^= True
            for _ in range(max_iter):
                res = D ^ np.bitwise_xor.reduce(self.fp[sel], axis=0) if sel.any() else D.copy()
                labT = int(np.bitwise_xor.reduce(self.lab[sel])) if sel.any() else 0
                wT = self.wt[sel].sum()
                cur = wT + self._label_min(self._lookup(res[None, :]), tgt_total ^ labT)[0]
                # single flips
                res1 = res[None, :] ^ self.fp
                lab1 = labT ^ self.lab
                w1 = wT + np.where(sel, -self.wt, self.wt)
                c1 = w1 + self._label_min(self._lookup(res1), tgt_total ^ lab1)
                i1 = int(np.argmin(c1))
                if c1[i1] < cur - 1e-9:
                    sel[i1] ^= True
                    continue
                if not self.pair_moves:
                    break
                # pair flips among the 60 best single flips and the selected mechanisms
                cand = np.unique(np.concatenate([np.argsort(c1)[:60], np.flatnonzero(sel)]))
                a_, b_ = np.triu_indices(len(cand), 1)
                ia, ib = cand[a_], cand[b_]
                res2 = res[None, :] ^ self.fp[ia] ^ self.fp[ib]
                lab2 = labT ^ self.lab[ia] ^ self.lab[ib]
                w2 = wT + np.where(sel[ia], -self.wt[ia], self.wt[ia]) + np.where(sel[ib], -self.wt[ib], self.wt[ib])
                c2 = w2 + self._label_min(self._lookup(res2), tgt_total ^ lab2)
                i2 = int(np.argmin(c2))
                if c2[i2] < cur - 1e-9:
                    sel[ia[i2]] ^= True
                    sel[ib[i2]] ^= True
                    continue
                break
            if cur < best_w:
                best_w, best_T = cur, [int(j) for j in self.js[sel]]
        return best_w, best_T


def anneal(t, srow, cls, starts, steps=3000, temps=(3.0, 0.05), seed=0, pool=None):
    """Simulated annealing over single flips of multi-round mechanisms (batched proposals): returns the lightest
    configuration of class cls met on the way, (weight, list of multi-round mechanisms)."""
    rng = np.random.default_rng(seed)
    sd = t.sd
    R, nl = t.R, t.nlab
    D = np.zeros(R, dtype=np.int64)
    for r in range(R):
        v = 0
        for b, row in enumerate(sd.rows_of[r]):
            if srow[row]:
                v |= 1 << b
        D[r] = v
    lam_obs = int(srow[t.lam]) if t.lam is not None else 0
    tgt_total = (2 * cls + lam_obs) if t.lam is not None else cls
    n = len(t.js)
    pool = np.arange(n) if pool is None else np.asarray(pool)
    best_w, best_sel = BIG, None
    for st in starts:
        sel = np.zeros(n, dtype=bool)
        for j in st:
            i = t.pos.get(int(j))
            if i is not None:
                sel[i] ^= True
        res = D ^ (np.bitwise_xor.reduce(t.fp[sel], axis=0) if sel.any() else 0)
        labT = int(np.bitwise_xor.reduce(t.lab[sel])) if sel.any() else 0
        wT = t.wt[sel].sum()
        cur = wT + t._label_min(t._lookup(res[None, :]), tgt_total ^ labT)[0]
        if cur < best_w:
            best_w, best_sel = cur, sel.copy()
        B = 64
        nb = max(1, steps // B)
        for it in range(nb):
            temp = temps[0] * (temps[1] / temps[0]) ** (it / max(nb - 1, 1))
            prop = rng.choice(pool, size=B)
            res1 = res[None, :] ^ t.fp[prop]
            lab1 = labT ^ t.lab[prop]
            w1 = wT + np.where(sel[prop], -t.wt[prop], t.wt[prop])
            c1 = w1 + t._label_min(t._lookup(res1), tgt_total ^ lab1)
            # Metropolis on the batch, sequential acceptance of the first accepted proposal
            u = rng.random(B)
            acc = np.flatnonzero((c1 < cur) | (u < np.exp(-(c1 - cur) / temp)))
            if len(acc):
                k = acc[np.argmin(c1[acc])] if (c1[acc] < cur).any() else acc[0]
                i = prop[k]
                sel[i] ^= True
                res = res1[k]
                labT = int(lab1[k])
                wT = w1[k]
                cur = c1[k]
                if cur < best_w - 1e-9:
                    best_w, best_sel = cur, sel.copy()
    return best_w, [int(j) for j in t.js[best_sel]]
