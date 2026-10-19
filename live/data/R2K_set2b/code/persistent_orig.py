"""Late persistent catalyst errors (main session, 2026-10-05).

The rule TL2 rejects every shot in which a catalyst check deviates in two or more slots, which is what a data error that
stays until the final readout does.  Such an error is harmless to the output when it appears late: while it lives,
every CC layer that targets its qutrit conjugates it with the branch bit of its control, so each check that sees it
reveals the parity of the branch bits of the layers since its creation.  That dephases the column qubits of those
layers (Z on each segment between consecutive detections, independently with probability 1/2), exactly as for a
transient.  If the error appears after the first layer of gate 2, the revealed parities never cover the whole column,
the outer code sees Z on known segments, and the decoder can account for them.  An error from gate 1 reveals the full
column parity (Zbar), and the extra mechanisms then make the shot's posterior large, so the threshold rejects it.

This module enumerates every single fault on the catalyst data from the PIR (the event list of post/transient.py),
with the checks that see it, its creation time and its dephasing segments, and builds for one shot:

  * the candidate persistent errors whose deviation pattern matches the observed one (at most one masked slot, the
    remaining deviations at most one per series),
  * the consistency of the final readout with a single error on the candidate's qutrit (so that lambda is read after
    correcting a known error, never by a guess on a fresh syndrome),
  * the extra Z-sector mechanisms (unions of segments) with weights relative to the no-flip outcome.

    P = Persistent(pir_path, lg_Z, mirror_Z, lam_soft)
    P.fit(D_accepted)                               # empirical single-slot deviation frequencies
    info = P.explain(D_row, fin_string)             # None or dict(lam=..., extras=[...], post=..., qutrit=...)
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

from post.transient import Transients, outcomes, cc_signatures  # noqa: E402
from post.softcat import CatalystSeries  # noqa: E402


class Persistent:
    def __init__(self, pir_path, lg, mirror, lam_soft, tr=None, cc_sig=None, catfinal=None):
        self.tr = tr if tr is not None else Transients(pir_path)
        self.lg = lg
        tr = self.tr
        cc_by_t = defaultdict(list)
        for idx, tk, r, q, t in tr.cc:
            cc_by_t[t].append((tk, idx))
        self.cc_by_t = {t: sorted(v) for t, v in cc_by_t.items()}
        # outer Z-sector signature of Z on the control of every CC op
        if cc_sig is None:
            sigs, m2 = cc_signatures(pir_path, lam_soft)
            assert m2.circuit.num_detectors == mirror.circuit.num_detectors
            node = {int(d): i for i, d in enumerate(lg.regs)}
            drop = set(int(x) for x in getattr(mirror, 'flag_cols', []))
            cc_sig = []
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
                cc_sig.append((frozenset(nodes), 2 * o + l))
        self.cc_sig = cc_sig
        cs = CatalystSeries(pir_path)
        self.det_ks = {}
        for key, ds in cs.series.items():
            for s, d in enumerate(ds):
                self.det_ks[d] = (key, s)
        self.cat_dets = np.array(sorted(self.det_ks), dtype=np.int64)
        self.series_len = {key: len(ds) for key, ds in cs.series.items()}
        self.catfinal = catfinal
        # tick of the logical shift between the gates (TX on catalyst data): a Z-type catalyst error present then makes
        # the shift add a branch-dependent phase, and an error from gate 1 reveals the full column parity, so every
        # hypothesis created before it counts as a failure
        self.t_shift = self._shift_tick(pir_path)
        self.final_elems = frozenset((i['key'], i['slot']) for i in tr.inst if i['group'] == 'final')
        self.T = self._table()
        self.by_elem = defaultdict(list)
        for pat in self.T:
            for e in pat:
                self.by_elem[e].append(pat)
        self.sig_cache = {}
        self.f1 = {}

    @staticmethod
    def _shift_tick(pir_path):
        tick = -1
        cat = None
        for line in open(pir_path):
            f = line.split()
            if not f:
                continue
            if f[0] == 'TICK':
                tick += 1
            elif f[0] == 'CATALYST':
                cat = set(int(x) for x in f[4:] if not x.startswith('init'))
            elif f[0] == 'TX' and cat is not None and any(int(x) in cat for x in f[1:]):
                return tick
        raise RuntimeError('no catalyst shift (TX) found')

    # ------------------------------------------------------------------------------------------------ enumeration
    def _table(self):
        """{pattern: {(qutrit, class, segments): probability}} for every single fault on the catalyst data that a pass
        check sees and no preparation check sees."""
        tr = self.tr
        T = defaultdict(lambda: defaultdict(float))
        by_q = defaultdict(list)
        for i in tr.inst:
            for t in i['inter']:
                by_q[t].append(i)
        for t, E in tr.ev.items():
            cc = self.cc_by_t.get(t, [])
            cct = np.array([tk for tk, _ in cc], dtype=float)
            cci = [i for _, i in cc]
            rel = by_q.get(t, [])
            for e in E:
                tau = float(e[0])
                for cls, pr, types in (('XO', 2 * e[1], ('Z',)), ('ZO', 2 * e[2], ('X',)), ('MX', 4 * e[3], ('X', 'Z'))):
                    if pr <= 0:
                        continue
                    seen = [i for i in rel if i['key'][0] in types and i['inter'][t] > tau]
                    if not seen:
                        continue
                    if any(i['stage'] == 'prep' for i in seen):
                        continue
                    pattern = frozenset((i['key'], i['slot']) for i in seen)
                    dt = sorted(set(i['tick'] for i in seen))
                    bounds = [tau] + dt
                    segs = []
                    for a_, b_ in zip(bounds[:-1], bounds[1:]):
                        s_ = tuple(cci[j] for j in np.flatnonzero((cct > a_) & (cct < b_)))
                        segs.append(s_)
                    segs = tuple(s for s in segs if s)
                    T[pattern][(t, cls, segs, tau < self.t_shift)] += pr
        return {k: dict(v) for k, v in T.items()}

    # --------------------------------------------------------------------------------------------------- per shot
    def fit(self, D):
        n = D.shape[0]
        cnt = D[:, self.cat_dets].sum(axis=0)
        self.f1 = {self.det_ks[int(d)]: max(float(c), 0.5) / n for d, c in zip(self.cat_dets, cnt)}
        self.n_fit = n

    def pattern(self, D_row):
        fired = self.cat_dets[D_row[self.cat_dets] != 0]
        return frozenset(self.det_ks[int(d)] for d in fired)

    def _outcome_sigs(self, segs):
        r = self.sig_cache.get(segs)
        if r is None:
            r = []
            for s, w in outcomes(segs):
                nodes = frozenset()
                tl = 0
                for i in s:
                    nd, tt = self.cc_sig[i]
                    nodes = nodes ^ nd
                    tl ^= tt
                r.append((nodes, tl, w))
            self.sig_cache[segs] = r
        return r

    def _final_ok(self, fin, t, cls):
        """the final readout's X-check syndrome is that of an error supported on qutrit t (zero for an X-type error);
        returns the lambda read after removing it, or None if inconsistent."""
        cf = self.catfinal
        M = np.array([int(ch) for ch in fin], dtype=np.int64)
        S = (cf.HX @ M) % 3
        if not S.any():
            return int((M @ cf.xL) % 3)
        if cls == 'XO':
            return None
        col = cf.HX[:, t] % 3
        for c in (1, 2):
            if np.array_equal((c * col) % 3, S):
                M2 = M.copy()
                M2[t] = (M2[t] - c) % 3          # Z^c on t shifts the X-basis readout of t by c
                if ((cf.HX @ M2) % 3).any():
                    continue
                return int((M2 @ cf.xL) % 3)
        return None

    def explain(self, D_row, fin, max_missing=0, max_extra=0):
        """None if no late persistent error explains the shot, else dict(lam, extras, post, cands)."""
        pat = self.pattern(D_row)
        if not pat:
            return None
        cands = set()
        for e in pat:
            cands.update(self.by_elem.get(e, ()))
        f1 = self.f1
        n_fit = getattr(self, 'n_fit', 1)
        hyps = []          # (weight, lam, segs)
        for cp in cands:
            if cp <= self.final_elems:
                continue                  # seen only by the final readout: lambda would rest on an unpinned guess
            miss = cp - pat
            if len(miss) > max_missing:
                continue
            resid = pat - cp
            if len(miss) + len(resid) > max_extra:
                continue                  # one persistent error and at most one other deviation (or masked slot)
            # the residual deviations must be at most one per series (isolated, measurement type)
            per = defaultdict(int)
            bad = False
            for (key, s) in resid:
                per[key] += 1
                if per[key] > 1:
                    bad = True
                    break
            if bad:
                continue
            wres = 1.0
            for c in resid:
                wres *= f1.get(c, 0.5 / n_fit)
            for c in miss:
                wres *= f1.get(c, 0.5 / n_fit)
            for (t, cls, segs, pre), pr in self.T[cp].items():
                lam = self._final_ok(fin, t, cls)
                if lam is None:
                    continue
                hyps.append((pr * wres, lam, segs, t, cls, pre))
        if not hyps:
            return None
        tot = sum(h[0] for h in hyps)
        p_pre = sum(h[0] for h in hyps if h[5]) / tot
        hyps = [h for h in hyps if not h[5]]
        if not hyps:
            return None
        tot_post = sum(h[0] for h in hyps)
        lam_w = defaultdict(float)
        for w, lam, segs, t, cls, pre in hyps:
            lam_w[lam] += w
        lam_best = max(lam_w, key=lambda k: lam_w[k])
        p_lam_wrong = (1.0 - lam_w[lam_best] / tot_post) * (1 - p_pre) + p_pre
        # Z extras: relative to the no-flip outcome of the hypotheses that read this lambda
        acc = defaultdict(float)
        w_noflip = 0.0
        for w, lam, segs, t, cls, pre in hyps:
            if lam != lam_best:
                continue
            pn = w / tot_post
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
        if w_noflip <= 0:
            w_noflip = 1e-300
        for (nodes, tl), p in acc.items():
            x = p / w_noflip
            extras.append((np.array(sorted(nodes), dtype=np.int64), tl, -math.log(max(x, 1e-300)), x))
        hb = max(hyps, key=lambda h: h[0])
        return dict(lam=lam_best, p_lam_wrong=p_lam_wrong, p_pre=p_pre, extras=extras, n_hyp=len(hyps),
                    t=hb[3], cls=hb[4])
