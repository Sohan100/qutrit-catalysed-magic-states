"""Catalyst posterior v4 for TL2 catalysts (agent R3P_posterior, 2026-10-09).  Copy-and-extend of C's catpost.py (v3).

What v3 missed (failures of recovered shots at est 1e-5..6e-5 in the catalyst-only k = 3 strata of dev22j):
  1. Silent transients.  Two faults on one catalyst qutrit inside one check window (created after one check, removed
     before the next check that would see it) leave no deviation, but the removal succeeds in one branch class only, so
     the shot reveals the parity of the column bits of the CC layers crossed.  Alone this is harmless (at most one
     group of layers).  Together with a recovered late persistent error, whose detections reveal the parities of the
     later groups, the revealed parities can multiply to the full column parity = Zbar: F = 1/2.
  2. Residual deviations.  v3 enumerated hypotheses with no residual deviation (MAX_RESID = 0).  When the observed
     pattern needs masks under every residual-free hypothesis, the hypotheses with one residual (or an early error with
     one masked detection plus a residual) were missing from the normalisation and p_fatal came out as 0.
  3. The fatal test.  v3: created before the first gate-2 CC on its qutrit.  v4: the GF(2) span of the parity vectors
     revealed by all errors of a hypothesis (persistent error segments, silent transients) contains the all-ones vector
     (F = 1/2), or the error is alive at the logical shift with a branch-dependent sign (v3 rule, kept).

est_cat4 = 0.5 p_span + 1.0 p_shift + 0.5 p_sil + 0.75 p_xl + 0.75 p_lw, where p_sil sums, over the primary
hypotheses, P(h | pattern) times the probability of one or two silent transients that complete the span of h.
The acceptance set is v3's (a hypothesis without residual must explain the pattern) unless ACC_RESID > 0.
"""
import math, os, sys, json, itertools
from collections import defaultdict
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from catpost import CatPosterior  # noqa: E402  (agent copy of C's v3, with hypothesis details exposed)


def span_set(vecs):
    """all GF(2) combinations of a list of int bit vectors"""
    basis = []
    for v in vecs:
        for b in basis:
            v = min(v, v ^ b)
        if v:
            basis.append(v)
    out = {0}
    for b in basis:
        out |= {x ^ b for x in out}
    return out


class CatPosterior4(CatPosterior):
    def __init__(self, *a, sil_scale=1.0, **k):
        super().__init__(*a, **k)
        tr = self.tr
        self.bit_of_cc = {idx: r for idx, tk, r, q, t in tr.cc}
        self.w = 1 + max(self.bit_of_cc.values())
        self.ONES = (1 << self.w) - 1
        self.sil_scale = sil_scale
        self._silent_table()
        self.par_cache = {}

    # ------------------------------------------------------------------------------------------- silent transients
    def _silent_table(self):
        """R[u]: probability per shot of a silent transient that reveals the parity vector u (int over column bits)."""
        tr = self.tr
        R = defaultdict(float)
        detail = defaultdict(float)
        cc_by_t = defaultdict(list)
        for idx, tk, r, q, t in tr.cc:
            cc_by_t[t].append((tk, r))
        n = len(tr.data)
        for t1 in range(n):
            E1 = tr.ev.get(t1)
            if E1 is None:
                continue
            cct = np.array([tk for tk, _ in sorted(cc_by_t[t1])], dtype=float)
            ccr = [r for _, r in sorted(cc_by_t[t1])]
            for cls, types, col in (('XO', ('Z',), 1), ('ZO', ('X',), 2), ('MX', ('Z', 'X'), 3)):
                # interaction ticks of the checks that see this class on t1 (prep, pass and final)
                it = sorted(set(i['inter'][t1] for i in tr.inst if t1 in i['inter'] and i['key'][0] in types))
                if not it:
                    continue
                nf = 2 if cls != 'MX' else 4
                opts = [(t1, E1)]
                if cls == 'XO':
                    opts += [(t2, tr.ev.get(t2)) for t2 in tr.partner['X'].get(t1, [])]
                elif cls == 'ZO':
                    opts += [(t2, tr.ev.get(t2)) for t2 in tr.partner['Z'].get(t1, [])]
                bounds = [-1e9] + it + [1e9]
                for lo, hi in zip(bounds[:-1], bounds[1:]):
                    # window (lo, hi): no check on t1 sees an error living inside it
                    m1 = (E1[:, 0] > lo) & (E1[:, 0] < hi)
                    if not m1.any():
                        continue
                    for t2, E2 in opts:
                        if E2 is None:
                            continue
                        m2 = (E2[:, 0] > lo) & (E2[:, 0] < hi)
                        if not m2.any():
                            continue
                        a1 = E1[m1]; a2 = E2[m2]
                        for e1 in a1:
                            tau1 = e1[0]
                            p1 = nf * e1[col]
                            if p1 <= 0:
                                continue
                            later = a2[a2[:, 0] > tau1]
                            for e2 in later:
                                tau2 = e2[0]
                                sel = np.flatnonzero((cct > tau1) & (cct < tau2))
                                if not len(sel):
                                    continue
                                u = 0
                                for j in sel:
                                    u ^= 1 << ccr[j]
                                if u == 0:
                                    continue
                                pr = p1 * 2 * e2[col] * 0.5      # removal: one of two Paulis; silent in half
                                if pr <= 0:
                                    continue
                                R[u] += pr * self.sil_scale
                                detail[(t1, cls, lo)] += pr
        self.R = dict(R)
        self.sil_detail = dict(detail)
        # second order: two independent silent transients
        R2 = defaultdict(float)
        items = list(self.R.items())
        for i, (u1, r1) in enumerate(items):
            R2[0] += 0.5 * r1 * r1
            for u2, r2 in items[i + 1:]:
                R2[u1 ^ u2] += r1 * r2
        self.R2 = dict(R2)
        self.R_tot = sum(self.R.values())

    def p_complete(self, sp):
        """probability that silent transients complete a span set sp (not containing ONES) to the full parity"""
        s = 0.0
        for v in sp:
            x = self.ONES ^ v
            s += self.R.get(x, 0.0) + self.R2.get(x, 0.0)
        return s

    def seg_par(self, segs):
        r = self.par_cache.get(segs)
        if r is None:
            r = []
            for sg in segs:
                u = 0
                for i in sg:
                    u ^= 1 << self.bit_of_cc[i]
                r.append(u)
            self.par_cache[segs] = r
        return r

    # ------------------------------------------------------------------------------------------------- per shot
    def explain4(self, D_row, fin, syn0, lam_raw, max_resid=2, acc_resid=0):
        pat = self.pattern(D_row)
        if not pat:
            return None
        f1 = self.f1
        n_fit = getattr(self, 'n_fit', 1)
        cands = set()
        for e in pat:
            cands.update(self.by_elem.get(e, ()))
        H = []
        fcache = {}
        acc_ok = False
        for cp in cands:
            final_only = cp <= self.final_elems
            if final_only and not self.allow_final_only:
                continue
            miss = cp - pat
            if len(miss) > self.max_missing:
                continue
            if self.early_masks_only and miss:
                okm = True
                for (key, s_) in miss:
                    if any(k2 == key and s2 < s_ for (k2, s2) in cp & pat):
                        okm = False
                        break
                if not okm:
                    continue
            resid = pat - cp
            if len(resid) > max_resid:
                continue
            per = defaultdict(int)
            bad = False
            for (key, s) in resid:
                per[key] += 1
                if per[key] > 1:
                    bad = True
                    break
            if bad:
                continue
            w = 1.0
            for c in resid:
                w *= f1.get(c, 0.5 / n_fit)
            for c in miss:
                w *= self.kappa_m * f1.get(c, 0.5 / n_fit)
            for (t, cls, segs, pre, tau), pr in self.T[cp].items():
                kk = (t, cls)
                if kk in fcache:
                    lam = fcache[kk]
                else:
                    lam = fcache[kk] = self._final_ok(fin, t, cls)
                if lam is None:
                    continue
                if len(resid) <= acc_resid:
                    acc_ok = True
                H.append((pr * w, t, cls, lam, segs, tau, len(miss), len(resid)))
        if not H:
            return None
        tot = 0.0
        o = defaultdict(float)
        lam_w = defaultdict(float)
        hyps = []
        for wgt, t, cls, lam, segs, tau, nmi, nre in H:
            V = self.seg_par(segs)
            sp = span_set(V)
            span_fatal = self.ONES in sp
            shift_fatal = tau < self.g2_first[t]
            tot += wgt
            if span_fatal:
                o['span'] += wgt
                continue
            if shift_fatal:
                o['shift'] += wgt
                continue
            o['ok'] += wgt
            o['sil'] += wgt * self.p_complete(sp)
            lam_w[lam] += wgt
            hyps.append((wgt, lam, segs, t, cls, tau, nmi, nre))
            if cls in ('XO', 'MX') and self.xl_pairs.get(t) and tau < self.last_cc[t]:
                xl = wgt * self._xl_ratio(t, self._interval(tau))
                o['xl'] += xl
                tot += xl
        adj = False
        if self.meas_nonadjacent:
            byk = defaultdict(set)
            for (key, s_) in pat:
                byk[key].add(s_)
            adj = any((s_ + 1) in v for v in byk.values() for s_ in v)
        wm = 0.0
        if syn0 and lam_raw == 1 and not adj:
            wm = 1.0
            for c in pat:
                wm *= f1.get(c, 0.5 / n_fit)
            tot += wm
            lam_w[1] += wm
        if tot <= 0 or not lam_w:
            return dict(lam=-1, est_cat=1.0, acc=False)
        lam_best = max(lam_w, key=lambda k: lam_w[k])
        good = sum(lam_w.values())
        p_lw = (good - lam_w[lam_best]) / tot
        p_span = o['span'] / tot
        p_shift = o['shift'] / tot
        p_sil = o['sil'] / tot
        p_xl = o['xl'] / tot
        est_cat = 0.5 * p_span + 1.0 * p_shift + 0.5 * p_sil + 0.75 * p_xl + 0.75 * p_lw
        # Z extras of the harmless hypotheses that read lam_best (as v3)
        acc = defaultdict(float)
        w_noflip = wm / max(lam_w[lam_best], 1e-300) if lam_best == 1 else 0.0
        for wgt, lam, segs, t, cls, tau, nmi, nre in hyps:
            if lam != lam_best:
                continue
            pn = wgt / lam_w[lam_best]
            if not segs:
                w_noflip += pn
                continue
            for nodes, tl, wt in self._outcome_sigs(segs):
                if not nodes and tl == 0:
                    w_noflip += pn * wt
                else:
                    acc[(nodes, tl)] += pn * wt
            w_noflip += pn / (1 << len(segs))
        extras = []
        w_noflip = max(w_noflip, 1e-300)
        for (nodes, tl), p in acc.items():
            x = p / w_noflip
            extras.append((np.array(sorted(nodes), dtype=np.int64), tl, -math.log(max(x, 1e-300)), x))
        top = max(hyps, key=lambda h: h[0]) if hyps else None
        return dict(lam=lam_best, est_cat=est_cat, p_span=p_span, p_shift=p_shift, p_sil=p_sil, p_xl=p_xl, p_lw=p_lw,
                    p_meas=wm / tot, extras=extras, n_hyp=len(H), acc=acc_ok,
                    map_t=(top[3] if top else -1), map_tau=(top[5] if top else -1.0),
                    map_nre=(top[7] if top else -1), map_nmi=(top[6] if top else -1))
