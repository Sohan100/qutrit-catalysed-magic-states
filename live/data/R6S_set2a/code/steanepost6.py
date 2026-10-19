"""Catalyst posterior for Steane-measured catalysts, round-6 search fix (agent R6S, from R2J's steanepost2.py v4).

Round-6 finding: when one slot of a sector holds a fired set that no set of at most two readout-type events
produces (common under SI1000, where block readout errors have rate 5p, and after Steane-factory faults), the base
likelihood of that slot is 1e-300.  Every single process that covers the slot then scores about +690 nats, the
top-24 list of singles that v4 pairs is filled with alternative explanations of that one slot, and an independent
persistent error elsewhere in the sector (the fatal class: an error copied onto a data qutrit by a faulty ancilla
block just before the logical shift) is never paired.  Its flags are charged to readout events and p_fatal comes out
near 1e-8 although the true path has F = 1/2.

Changes, each switchable:
  cand='perq'  the singles that enter the pair search are the top M by score, plus the best NPQ processes of every
               qutrit, plus the top M by a score in which impossible slots count as log(FLOOR) instead of log(1e-300)
               (so processes that explain the rest of the record are ranked too).  'top' = v4.
  w3=True      the readout-type events of one slot may have weight 3 (probability m^3 per triple and amplitudes),
               so a slot with three readout errors is possible instead of impossible.
The rest (priors, fatal fractions, same-qutrit pairs, third processes, extras) is v4 unchanged.
    M = SteanePost6(pir, lg, mirror, lam_soft, cand='perq', w3=True)
"""
import itertools
import math
import os
import sys

import numpy as np

sys.path.insert(0, '/tmp/claude-0/decstudy/R4S_set2a/code')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from steanepost2 import SteanePost  # noqa: E402


class SteanePost6(SteanePost):
    def __init__(self, pir, lg=None, mirror=None, lam_soft=None, cand='perq', w3=True, npq=2, floor=1e-12, blk=None,
                 **kw):
        self.cand = cand
        self.w3 = w3
        self.npq = npq
        self.floor = floor
        self.blk = blk            # json of blkrates.py: creation of persistent data errors by the ancilla blocks
        super().__init__(pir, lg, mirror, lam_soft, **kw)

    def _rates(self):
        """v7 option: before the v4 rates, add the block-injection events (rate per sector, qutrit and interval from
        the single-fault census, kind 'blk') at the coupling tick of the injecting block: X-type errors from the X
        block at its coupling inside a Z-sector interval, Z-type errors from the Z block inside an X-sector interval."""
        if self.blk and not getattr(self, '_blk_done', False):
            import json as _json
            R = _json.load(open(self.blk))['rates']['blk']
            TL = self.TL
            add = {}
            for key, r in R.items():
                s, j, c = key.split(',')
                j, c = int(j), int(c)
                if s == 'Z':
                    if c < 1 or c - 1 >= len(TL.cpl['X']):
                        continue
                    ev = (TL.cpl['X'][c - 1] + 0.1, r / 2, 0.0, 0.0)
                else:
                    if c >= len(TL.cpl['Z']):
                        continue
                    ev = (TL.cpl['Z'][c] + 0.1, 0.0, r / 2, 0.0)
                add.setdefault(j, []).append(ev)
            for j, evs in add.items():
                old = TL.ev.get(j)
                rows = (list(map(tuple, old)) if old is not None else []) + evs
                TL.ev[j] = np.array(sorted(rows))
            self._blk_done = True
        super()._rates()

    # ------------------------------------------------------------------ slot likelihood tables (weight 3 added)
    def _tables(self):
        super()._tables()
        if not self.w3:
            return
        n = self.n
        for s in 'XZ':
            H = self.SL.H[s]
            r = H.shape[0]
            pw = (1 << np.arange(r))
            R3 = []
            for j, k, l in itertools.combinations(range(n), 3):
                for a in (1, 2):
                    for b in (1, 2):
                        for c in (1, 2):
                            R3.append((a * H[:, j] + b * H[:, k] + c * H[:, l]) % 3)
            R3 = np.array(R3)
            C3 = np.zeros((len(self.Psets), 1 << r))
            for pi, P in enumerate(self.Psets):
                amps = list(itertools.product((1, 2), repeat=len(P)))
                for A in amps:
                    v = np.zeros(r, dtype=np.int64)
                    for j, a in zip(P, A):
                        v = (v + a * H[:, j]) % 3
                    codes = ((((v[None, :] + R3) % 3) != 0).astype(np.int64) * pw).sum(axis=1)
                    C3[pi] += np.bincount(codes, minlength=1 << r) / len(amps)
            self.coef[s] = np.concatenate([self.coef[s], C3[None]], axis=0)

    def logL(self, s):
        C = self.coef[s]
        m = self.mu[s] / 2.0
        L = C[0][:, None, :] + C[1][:, None, :] * m[None, :, None] + C[2][:, None, :] * (m ** 2)[None, :, None]
        if C.shape[0] > 3:
            L = L + C[3][:, None, :] * (m ** 3)[None, :, None]
        return np.log(np.maximum(L, 1e-300))

    # ------------------------------------------------------------------ per-sector posterior, wider search
    def _pidx_arr(self):
        P = getattr(self, '_PA', None)
        if P is None:
            n = self.n
            P = np.full((n, n), -1, dtype=np.int64)
            for (j, k), i in ((key, i) for key, i in self.Pidx.items() if len(key) == 2):
                P[j, k] = i
                P[k, j] = i
            self._PA = P
        return P

    def sector_post(self, s, codes, M=24, top=1e-7):
        """as steanepost2.SteanePost.sector_post (v4), vectorized, with the wider candidate set when cand='perq'"""
        LL = self.LL[s]
        K = self.K[s]
        n = self.n
        ks = np.arange(K)
        LE = LL[0, ks, codes]
        L1 = LL[1:1 + n][:, ks, codes]
        D1 = L1 - LE[None, :]
        P1 = np.concatenate([np.zeros((n, 1)), np.cumsum(D1, axis=1)], axis=1)
        A, B = self.ab[s]
        S1 = P1[:, B] - P1[:, A] + self.lprior[s]                     # (n, NAB)
        NAB = S1.shape[1]
        base = LE.sum()
        flat = S1.ravel()
        Mt = min(M, flat.size)
        topi = np.argpartition(-flat, Mt - 1)[:Mt]
        if self.cand == 'perq':
            kk = min(self.npq, NAB)
            bj = np.argpartition(-S1, kk - 1, axis=1)[:, :kk]
            extra = [(np.arange(n)[:, None] * NAB + bj).ravel()]
            lf = math.log(self.floor)
            if (LE < lf).any():
                LEf = np.maximum(LE, lf)
                D1f = np.maximum(L1, lf) - LEf[None, :]
                P1f = np.concatenate([np.zeros((n, 1)), np.cumsum(D1f, axis=1)], axis=1)
                S1f = (P1f[:, B] - P1f[:, A] + self.lprior[s]).ravel()
                extra.append(np.argpartition(-S1f, Mt - 1)[:Mt])
            topi = np.unique(np.concatenate([topi] + extra))
        topi = topi[np.argsort(-flat[topi], kind='stable')]
        M = len(topi)
        js = topi // NAB
        qs = topi % NAB
        sc = flat[topi]
        ac, bc = A[qs], B[qs]
        iu, iv = np.triu_indices(M, 1)
        dj = js[iu] != js[iv]
        iu, iv = iu[dj], iv[dj]
        lo = np.maximum(ac[iu], ac[iv])
        hi = np.minimum(bc[iu], bc[iv])
        ov = np.zeros(len(iu))
        ol = lo < hi
        if ol.any():
            j1 = np.minimum(js[iu], js[iv])[ol]
            j2 = np.maximum(js[iu], js[iv])[ol]
            uq, inv = np.unique(j1 * n + j2, return_inverse=True)
            u1, u2 = uq // n, uq % n
            pidx = self._pidx_arr()[u1, u2]
            L2 = LL[pidx[:, None], ks[None, :], codes[None, :]]
            Q = np.concatenate([np.zeros((len(uq), 1)), np.cumsum(L2 - LE[None, :] - D1[u1] - D1[u2], axis=1)], axis=1)
            ov[ol] = Q[inv, hi[ol]] - Q[inv, lo[ol]]
        pr_ll = list(sc[iu] + sc[iv] + ov)
        pr_h = [(int(u), int(v)) for u, v in zip(iu, iv)]
        disj = self.disj.get(s)
        if disj is None:
            disj = self.disj[s] = np.argwhere(B[:, None] <= A[None, :])
        seen_j = []
        nsame = 4 if self.cand != 'perq' else n
        for u in range(M):
            j = int(js[u])
            if j in seen_j:
                continue
            seen_j.append(j)
            if len(seen_j) > nsame:
                break
            V = S1[j][disj[:, 0]] + S1[j][disj[:, 1]]
            keep = np.flatnonzero(V > sc[0] - 40.0)
            for k in keep:
                pr_ll.append(float(V[k]))
                pr_h.append(('same', j, int(disj[k, 0]), int(disj[k, 1])))

        def procs_of(h):
            if h[0] == 'same':
                return [(h[1], h[2]), (h[1], h[3])]
            u, v = h
            return [(int(js[u]), int(qs[u])), (int(js[v]), int(qs[v]))]
        n2 = len(pr_ll)
        if n2:
            prv = np.array(pr_ll)
            order = np.argsort(-prv)[:30]
            for k in order:
                ps2 = procs_of(pr_h[k])
                ivs = [(int(A[q]), int(B[q])) for _, q in ps2]
                ok = np.ones(M, bool)
                for a, b in ivs:
                    ok &= (bc <= a) | (ac >= b)
                for (jj, qq) in ps2:
                    ok &= ~((js == jj) & (qs == qq))
                for u in np.flatnonzero(ok):
                    pr_ll.append(pr_ll[k] + float(sc[u]))
                    pr_h.append(('tri', ps2[0], ps2[1], (int(js[u]), int(qs[u]))))
        pr_ll = np.array(pr_ll) if pr_ll else np.zeros(0)
        mx = max(0.0, flat.max(), pr_ll.max() if len(pr_ll) else -np.inf)
        w0 = math.exp(0.0 - mx)
        W1 = np.exp(S1 - mx)
        W2 = np.exp(pr_ll - mx)
        tot = w0 + W1.sum() + W2.sum()
        phi = self.phi[s]
        pf = (W1 * phi).sum()
        npair = len(iu)
        if npair:
            f1 = phi[js[iu], qs[iu]]
            f2 = phi[js[iv], qs[iv]]
            pf += (W2[:npair] * (1 - (1 - f1) * (1 - f2))).sum()
        for k in range(npair, len(pr_h)):
            h = pr_h[k]
            if h[0] == 'tri':
                q = 1.0
                for (jj, qq) in h[1:]:
                    q *= 1 - phi[jj, qq]
                pf += W2[k] * (1 - q)
                continue
            f1 = phi[h[1], h[2]]
            f2 = phi[h[1], h[3]]
            pf += W2[k] * (1 - (1 - f1) * (1 - f2))
        pf /= tot
        out = []
        thr = top * tot
        if w0 > thr:
            out.append((w0 / tot, ()))
        for j, q in zip(*np.nonzero(W1 > thr)):
            out.append((W1[j, q] / tot, ((int(j), int(q)),)))
        for k in np.flatnonzero(W2 > thr):
            h = pr_h[k]
            if h[0] == 'tri':
                out.append((W2[k] / tot, tuple((int(a), int(b)) for a, b in h[1:])))
            elif h[0] == 'same':
                out.append((W2[k] / tot, ((h[1], h[2]), (h[1], h[3]))))
            else:
                u, v = h
                out.append((W2[k] / tot, ((int(js[u]), int(qs[u])), (int(js[v]), int(qs[v])))))
        out.sort(key=lambda x: -x[0])
        return out, float(pf), base + mx + math.log(tot)
