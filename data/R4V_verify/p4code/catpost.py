"""Qutrit-side posterior for shots that the hard catalyst rule rejects (agent C_catrule, 2026-10-09).

Copy-and-extend of post/persistent.py.  For a shot whose catalyst deviation pattern fails TL2, enumerate the low-weight
catalyst histories that reproduce it:
  * one persistent data error (qutrit t, class XO/ZO/MX, creation time tau) seen by every later slot of its checks,
    with up to `max_missing` of its detections hidden by measurement-type faults (weight kappa_m * f1 each) and up to
    `max_resid` other isolated deviations (weight f1 each, at most one per series);
  * X-hat_L completion: for X-type classes on a catalyst with d_X = 3, two X errors created in the same interval on the
    other qutrits of a minimum-weight X logical through t give the same pattern (rate R_a R_b / 2), harmful while a CC
    layer remains after them;
  * measurement-only: every deviation independent (weight prod f1), only when the final syndrome is zero.
Harm per hypothesis: created before the first gate-2 CC layer on its qutrit -> the full column parity is revealed
(F = 1/2); X_L completion -> wrong kickback; lambda read wrong after the correction -> masked layer flip.
Returns est_cat = 0.5 p_fatal + 0.75 p_XL + 0.75 p_lam_wrong and Z-sector extras (dephasing segments) of the harmless
hypotheses for post/liftgap_t.decode_with_extras.
"""
import math, os, sys, json
from collections import defaultdict
import numpy as np

for _p in ('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim', os.getcwd()):
    if os.path.isdir(_p):
        sys.path.insert(0, _p)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from persistent_orig import Persistent  # noqa: E402  (copy of post/persistent.py)


class CatPosterior(Persistent):
    def __init__(self, pir_path, lg, mirror, lam_soft, catfinal, kappa_m=0.5, max_missing=2, max_resid=1,
                 xl=True, cc_sig=None, tr=None):
        super().__init__(pir_path, lg, mirror, lam_soft, tr=tr, cc_sig=cc_sig, catfinal=catfinal)
        self.kappa_m = kappa_m
        self.allow_final_only = True
        self.early_masks_only = bool(int(os.environ.get('EARLY_MASKS_ONLY', '1')))
        self.meas_nonadjacent = bool(int(os.environ.get('MEAS_NONADJ', '1')))
        self.max_missing = max_missing
        self.max_resid = max_resid
        tr = self.tr
        # layers per gate and the first / last gate-2 CC tick per qutrit
        nlay = len(set(r for _, _, r, _, _ in tr.cc))
        self.g2_first = {}
        self.last_cc = {}
        for t, lst in self.cc_by_t.items():
            ticks = [tk for tk, _ in lst]
            self.g2_first[t] = ticks[nlay] if len(ticks) > nlay else ticks[-1]
            self.last_cc[t] = ticks[-1]
        self.slot_ticks = {key: [i['tick'] for i in lst] for key, lst in tr.series.items()}
        # pass check ticks (interval boundaries)
        self.check_ticks = sorted(set(i['tick'] for i in tr.inst if i['stage'] == 'pass'))
        # X logical completion pairs (d_X = 3 catalysts only)
        cat = json.load(open(pir_path[:-4] + '.catalyst.json'))
        cat = cat[0] if isinstance(cat, list) else cat
        self.dX = int(cat.get('dX', cat.get('d', 3)))
        self.xl_pairs = defaultdict(list)
        if xl and self.dX <= 3:
            for sup in cat.get('min_weight_X_logical_supports', []):
                for t in sup:
                    rest = [q for q in sup if q != t]
                    self.xl_pairs[t].append(tuple(rest))
        # X-type event rate per qutrit per check interval
        self.RX = defaultdict(float)
        for q, E in tr.ev.items():
            for row in E:
                k = self._interval(float(row[0]))
                self.RX[(q, k)] += 2 * row[1] + 4 * row[3]

    def _table(self):
        """as Persistent._table, with the creation time tau kept: key (t, cls, segs, pre, tau)"""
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
                    T[pattern][(t, cls, segs, tau < self.t_shift, tau)] += pr
        return {k: dict(v) for k, v in T.items()}

    def _xl_ratio(self, t, k):
        c = self._xlc.get((t, k)) if hasattr(self, '_xlc') else None
        if c is None:
            if not hasattr(self, '_xlc'):
                self._xlc = {}
            rt = self.RX[(t, k)]
            c = (sum(self.RX[(a, k)] * self.RX[(b, k)] for a, b in self.xl_pairs[t]) / rt) if rt > 0 else 0.0
            self._xlc[(t, k)] = c
        return c

    def _interval(self, tau):
        for k, tk in enumerate(self.check_ticks):
            if tau < tk:
                return k
        return len(self.check_ticks)

    def explain2(self, D_row, fin, syn0, lam_raw):
        pat = self.pattern(D_row)
        if not pat:
            return None
        f1 = self.f1
        n_fit = getattr(self, 'n_fit', 1)
        cands = set()
        for e in pat:
            cands.update(self.by_elem.get(e, ()))
        H = []       # (weight, kind, lam, segs, harm)  kind: 'ok', 'fatal', 'xl', 'meas'
        fcache = {}
        for cp in cands:
            final_only = cp <= self.final_elems
            if final_only and not self.allow_final_only:
                continue
            miss = cp - pat
            if len(miss) > self.max_missing:
                continue
            if self.early_masks_only and miss:
                # a persistent error deviates in every slot after its creation: a hidden detection can only precede
                # every observed detection of the same series (masks after an observed deviation describe a
                # transient, which this model does not hold)
                okm = True
                for (key, s_) in miss:
                    if any(k2 == key and s2 < s_ for (k2, s2) in cp & pat):
                        okm = False
                        break
                if not okm:
                    continue
            resid = pat - cp
            if len(resid) > self.max_resid:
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
                H.append([pr * w, t, cls, lam, segs, tau, pr, len(miss), len(resid)])
        if not H:
            return None
        out = defaultdict(float)
        hyps = []
        for wgt, t, cls, lam, segs, tau, pr, nmi, nre in H:
            # created before the first gate-2 CC op on t: the error spans every gate-2 layer of t and reveals the
            # full column parity
            fatal = tau < self.g2_first[t]
            if fatal:
                out['fatal'] += wgt
                hyps.append((wgt, 'fatal', lam, segs, t, cls, tau, nmi))
                continue
            hyps.append((wgt, 'ok', lam, segs, t, cls, tau, nmi))
            out['ok'] += wgt
            if cls in ('XO', 'MX') and self.xl_pairs.get(t) and tau < self.last_cc[t]:
                # two X errors in the same check interval completing a minimum-weight X logical through t
                out['xl'] += wgt * self._xl_ratio(t, self._interval(tau))
        tot = out['ok'] + out['fatal'] + out['xl']
        adj = False
        if self.meas_nonadjacent:
            byk = defaultdict(set)
            for (key, s_) in pat:
                byk[key].add(s_)
            adj = any((s_ + 1) in v for v in byk.values() for s_ in v)
        if syn0 and lam_raw == 1 and not adj:
            wm = 1.0
            for c in pat:
                wm *= f1.get(c, 0.5 / n_fit)
            out['meas'] = wm
            tot += wm
        if tot <= 0:
            return None
        # lambda: among harmless hypotheses (ok + meas)
        lam_w = defaultdict(float)
        for wgt, kind, lam, segs, t, cls, _tau, _nmi in hyps:
            if kind == 'ok':
                lam_w[lam] += wgt
        if out.get('meas', 0) > 0:
            lam_w[1] += out['meas']
        if not lam_w:
            return dict(lam=-1, est_cat=1.0, p_fatal=1.0, p_xl=0.0, p_lw=0.0, extras=[], n_hyp=len(hyps))
        lam_best = max(lam_w, key=lambda k: lam_w[k])
        good = sum(lam_w.values())
        p_lw = (good - lam_w[lam_best]) / tot
        p_fatal = out['fatal'] / tot
        p_xl = out['xl'] / tot
        est_cat = 0.5 * p_fatal + 0.75 * p_xl + 0.75 * p_lw
        # Z extras from the harmless hypotheses that read lam_best, relative to their no-flip outcome
        acc = defaultdict(float)
        w_noflip = out.get('meas', 0.0) / max(lam_w[lam_best], 1e-300) if lam_best == 1 else 0.0
        for wgt, kind, lam, segs, t, cls, _tau, _nmi in hyps:
            if kind != 'ok' or lam != lam_best:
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
        top = sorted(hyps, key=lambda h: -h[0])[:8]
        return dict(lam=lam_best, est_cat=est_cat, p_fatal=p_fatal, p_xl=p_xl, p_lw=p_lw, extras=extras,
                    n_hyp=len(hyps), meas=out.get('meas', 0.0) / tot,
                    top=[(round(h[0] / tot, 6), h[1], h[2], h[4], h[5], h[6], h[7]) for h in top])

