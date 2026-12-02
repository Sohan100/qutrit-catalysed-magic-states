"""R12R: model of the real-time catalyst correction (RC, Z type) for acceptance and Z-sector decoding.

The circuit (code/mkrc.py) runs an RTDEC LUT3 (id >= 950) after some pass cycles: mode A corrects from the absolute
X-check values of that cycle, mode U (REQ r_k + r_{k-1} = 0) only undoes the error a mode-A correction made at the
previous cycle from a measurement error.  With RC an X-check deviation at a mode-A slot is corrected at once, so:
  D(t, s)  a Z-type data error on catalyst qutrit t created before slot s (after slot s-1): every X check of t
           deviates at slot s, RC removes it.  The error lived through the CC layers on t between its creation and
           slot s (one dephasing segment, creation time integrated over the PIR's noise locations).
  M(k, s)  a measurement-type deviation of X check k at mode-A slot s: RC writes a Z error on c(k) (the LUT's qutrit
           for that one-check syndrome), the checks of c(k) deviate at slot s+1 and the next RC (A or U) removes it.
           Segment: the CC layers on c(k) between slot s and slot s+1.
  I(k, s)  an isolated deviation where no RC follows it (slots after the last RC, the final readout): no dephasing.
A row has RC activity when an X check deviates at a mode-A slot.  Such a row is accepted (X side) when its X-check
deviation set is the disjoint union of at most two events; the Z side keeps TL2.  Its Z-sector extras are the
dephasing outcomes of the explaining events (posterior over the explanations), as TransientExtras gives them.
Rows without RC activity keep TL2 and the 2-fault transient extras; C (catpost) never recovers an RC row."""
import os, sys, json, math
from collections import defaultdict
from itertools import combinations
import numpy as np

for _p in ('@QCAT_ROOT@/root/home/claude/work/protosim',):
    if _p not in sys.path:
        sys.path.insert(0, _p)
from post.transient import Transients  # noqa: E402
from post.softcat import CatalystSeries  # noqa: E402

RC_ID0 = 950
LUTZ = '@QCAT_ROOT@/root/home/claude/work/protosim/gadgets/luts/qsurf_3x3_Z.json'


def rc_config(pir):
    """[(id, tick, mode)] of the RC decoders of a PIR (mode A, or U when it has a REQ; T when the table corrects only
    the two-check syndromes, code/mkrc.py with RC_LUT=luts/qsurf_3x3_Z_two.json)."""
    out = []
    tick = -1
    for line in open(pir):
        if line.startswith('TICK'):
            tick += 1
            continue
        if line.startswith('RTDEC LUT3'):
            t = line.split()
            if int(t[2]) >= RC_ID0:
                md = 'T' if '_two' in t[4] else ('U' if ' REQ ' in line else 'A')
                out.append((int(t[2]), tick, md))
    return out


class RCModel:
    def __init__(self, pir, p_meas=None):
        self.pir = pir
        self.cfg = rc_config(pir)
        self.active = bool(self.cfg)
        if not self.active:
            return
        tr = Transients(pir)
        self.tr = tr
        cs = CatalystSeries(pir)
        meta = json.load(open(pir[:-4] + '.meta.json'))['meta']['catalyst']
        HX = np.array(meta['HX']) % 3
        self.xkeys = [('X', tuple(int(j) for j in np.flatnonzero(h))) for h in HX]
        self.zkeys = [k for k in cs.series if k[0] == 'Z']
        self.det_x = {k: cs.series[k] for k in self.xkeys}
        self.det_z = {k: cs.series[k] for k in self.zkeys}
        self.nslot = len(self.det_x[self.xkeys[0]])
        # pass instances per (key, slot)
        inst = {}
        prep_last = {}
        for i in tr.inst:
            if i['key'][0] != 'X':
                continue
            if i['stage'] == 'prep':
                if i['key'] not in prep_last or i['tick'] > prep_last[i['key']]['tick']:
                    prep_last[i['key']] = i
                continue
            inst[(i['key'], i['slot'])] = i
        self.inst = inst
        self.slot_tick = [inst[(self.xkeys[0], s)]['tick'] for s in range(self.nslot)]
        tick2slot = {t: s for s, t in enumerate(self.slot_tick)}
        self.mode = {}
        for _, tk, md in self.cfg:
            if tk not in tick2slot:
                raise RuntimeError('RC at tick %d is not a pass X-check slot %s' % (tk, self.slot_tick))
            self.mode[tick2slot[tk]] = md
        self.two = any(m == 'T' for m in self.mode.values())
        self.aslots = sorted(s for s, m in self.mode.items() if m in ('A', 'T'))
        # LUT qutrit of a one-check syndrome
        lut = json.load(open(LUTZ))
        tab, n = lut['table'], lut['n']
        self.cq = {}
        for i, k in enumerate(self.xkeys):
            e = tab[(3 ** i) * n:(3 ** i + 1) * n]
            nz = [j for j, ch in enumerate(e) if ch != '0']
            assert len(nz) == 1
            self.cq[k] = nz[0]
        self.keys_of = {t: [k for k in self.xkeys if t in k[1]] for t in range(len(tr.data))}
        cc_by_t = defaultdict(list)
        for idx, tk, r, q, t in tr.cc:
            cc_by_t[t].append((tk, idx))
        self.cc_by_t = {t: sorted(v) for t, v in cc_by_t.items()}
        # measurement-type deviation rate per X check and slot
        self.p_meas = p_meas if p_meas is not None else self._meas_rate()
        self._build(prep_last)

    def _meas_rate(self):
        # the X-check ancilla's own faults: readout flip plus 2/3 of its one-qutrit noise between reset and readout
        nm = os.path.basename(self.pir)
        p = None
        for tok in nm.replace('.pir', '').split('_'):
            try:
                p = float(tok)
            except ValueError:
                pass
        p = p or 1e-3
        return 6.0 * p if 'SI1000' in nm else 4.0 * p

    def segs_between(self, t, a, b):
        return tuple(i for tk, i in self.cc_by_t.get(t, []) if a < tk < b)

    def _build(self, prep_last):
        if getattr(self, 'two', False):
            return self._build_two(prep_last)
        tr = self.tr
        ev = tr.ev
        self.events = []      # dict(kind, pattern frozenset, rate, segdist {segs tuple-of-tuples: weight}, t)
        for t in range(len(tr.data)):
            ks = self.keys_of[t]
            if not ks:
                continue
            E = ev.get(t)
            if E is None:
                continue
            for s in self.aslots:
                hi = min(self.inst[(k, s)]['inter'][t] for k in ks)
                if s == 0:
                    lo = max((prep_last[k]['inter'].get(t, -1e9) for k in ks if k in prep_last), default=-1e9)
                else:
                    lo = max(self.inst[(k, s - 1)]['inter'][t] for k in ks)
                sd = defaultdict(float)
                R = 0.0
                for e in E:
                    tau = float(e[0])
                    if not (lo < tau < hi):
                        continue
                    w = 2.0 * float(e[2])
                    if w <= 0:
                        continue
                    seg = self.segs_between(t, tau, self.slot_tick[s])
                    sd[(seg,) if seg else ()] += w
                    R += w
                if R > 0:
                    self.events.append(dict(kind='D', t=t, s=s, pattern=frozenset((k, s) for k in ks), rate=R,
                                            segdist=dict(sd)))
                # masked variant: created in the interval before slot s-1, its detections at slot s-1 hidden by
                # measurement errors (one per check of t), seen and corrected at slot s: two dephasing segments
                if s >= 1 and (s - 1) in self.mode:
                    hi2 = min(self.inst[(k, s - 1)]['inter'][t] for k in ks)
                    if s - 1 == 0:
                        lo2 = max((prep_last[k]['inter'].get(t, -1e9) for k in ks if k in prep_last), default=-1e9)
                    else:
                        lo2 = max(self.inst[(k, s - 2)]['inter'][t] for k in ks)
                    sd2 = defaultdict(float)
                    R2 = 0.0
                    s2 = self.segs_between(t, self.slot_tick[s - 1], self.slot_tick[s])
                    for e in E:
                        tau = float(e[0])
                        if not (lo2 < tau < hi2):
                            continue
                        w = 2.0 * float(e[2]) * self.p_meas ** len(ks)
                        if w <= 0:
                            continue
                        s1 = self.segs_between(t, tau, self.slot_tick[s - 1])
                        sd2[tuple(x for x in (s1, s2) if x)] += w
                        R2 += w
                    if R2 > 0:
                        self.events.append(dict(kind='Dm', t=t, s=s, pattern=frozenset((k, s) for k in ks), rate=R2,
                                                segdist=dict(sd2)))
        for k in self.xkeys:
            c = self.cq[k]
            for s in range(self.nslot):
                nxt = s + 1
                if self.mode.get(s) == 'A' and nxt < self.nslot and self.mode.get(nxt) in ('A', 'U'):
                    seg = self.segs_between(c, self.slot_tick[s], self.slot_tick[nxt])
                    pat = frozenset([(k, s)] + [(k2, nxt) for k2 in self.keys_of[c]])
                    self.events.append(dict(kind='M', t=c, s=s, pattern=pat, rate=self.p_meas,
                                            segdist={((seg,) if seg else ()): 1.0}))
                elif self.mode.get(s) != 'A':
                    self.events.append(dict(kind='I', t=-1, s=s, pattern=frozenset([(k, s)]), rate=self.p_meas,
                                            segdist={(): 1.0}))
        # Dw: a data error on a one-check qutrit t whose detection at slot s is shifted (not hidden) by a measurement
        # error: RC applies the wrong power, the residual lives to slot s+1 where RC removes it (pattern of M(k, s))
        for t in range(len(tr.data)):
            ks = self.keys_of[t]
            if len(ks) != 1:
                continue
            k = ks[0]
            c = self.cq[k]
            for e0 in [e for e in self.events if e['kind'] == 'D' and e['t'] == t]:
                s = e0['s']
                nxt = s + 1
                if not (nxt < self.nslot and self.mode.get(nxt) in ('A', 'U')):
                    continue
                s2 = self.segs_between(c, self.slot_tick[s], self.slot_tick[nxt])
                sd = defaultdict(float)
                for segs, w in e0['segdist'].items():
                    sd[tuple(x for x in (segs[0] if segs else (), s2) if x)] += w * 0.5 * self.p_meas
                self.events.append(dict(kind='Dw', t=t, s=s, pattern=frozenset([(k, s), (k, nxt)]),
                                        rate=e0['rate'] * 0.5 * self.p_meas, segdist=dict(sd)))
        # MC: a Z error on a two-check qutrit between the two checks' interactions in cycle s: one check sees it at
        # s, RC corrects the wrong qutrit, the other check sees the residual at s+1, RC completes a Z logical
        for t in range(len(tr.data)):
            ks = self.keys_of[t]
            if len(ks) != 2:
                continue
            E = ev.get(t)
            for s in self.aslots:
                nxt = s + 1
                if not (nxt < self.nslot and self.mode.get(nxt) in ('A', 'U')):
                    continue
                for k1 in ks:
                    k2 = [k for k in ks if k != k1][0]
                    a, b = self.inst[(k2, s)]['inter'][t], self.inst[(k1, s)]['inter'][t]
                    if not a < b:
                        continue
                    R = sum(2.0 * float(e[2]) for e in E if a < float(e[0]) < b)
                    if R > 0:
                        self.events.append(dict(kind='MC', t=t, s=s, pattern=frozenset([(k1, s), (k2, nxt)]),
                                                rate=R, segdist={(): 1.0}))
        # Mc: a measurement-type deviation of check k at mode-A slot s, RC writes Z on c = c(k), and a Z error on c or on
        # its one-check partner (same syndrome) cancels it before slot s+1: only (k, s) deviates, the window is the CC
        # layers on c from slot s to the cancelling fault (pattern of D(c, s))
        for k in self.xkeys:
            c = self.cq[k]
            part = [t for t in range(len(tr.data)) if self.keys_of[t] == [k]]
            for s in self.aslots:
                nxt = s + 1
                if not nxt < self.nslot:
                    continue
                hi = min(self.inst[(k2, nxt)]['inter'][c] for k2 in self.keys_of[c])
                sd = defaultdict(float)
                R = 0.0
                for t2 in part:
                    hi2 = min(self.inst[(k2, nxt)]['inter'][t2] for k2 in self.keys_of[t2])
                    for e in ev.get(t2, []):
                        tau = float(e[0])
                        if not (self.slot_tick[s] < tau < min(hi, hi2)):
                            continue
                        w = 0.5 * 2.0 * float(e[2]) * self.p_meas
                        seg = self.segs_between(c, self.slot_tick[s], tau)
                        sd[(seg,) if seg else ()] += w
                        R += w
                if R > 0:
                    self.events.append(dict(kind='Mc', t=c, s=s, pattern=frozenset([(k, s)]), rate=R, segdist=dict(sd)))
        self.col = {idx: r for idx, tk, r, q, t in tr.cc}
        self.ncol = len(set(self.col.values()))
        self.by_elem = defaultdict(list)
        for j, e in enumerate(self.events):
            for x in e['pattern']:
                self.by_elem[x].append(j)
        self.xdet = {}
        for k in self.xkeys:
            for s, d in enumerate(self.det_x[k]):
                self.xdet[d] = (k, s)
        self.xdet_ids = np.array(sorted(self.xdet), dtype=np.int64)
        self.adet = np.array(sorted(self.det_x[k][s] for k in self.xkeys for s in self.aslots), dtype=np.int64)

    def _build_two(self, prep_last):
        """two-check mode: RC corrects only a weight-1 Z error on a qutrit with two X checks (3, 4, 5); events
        D(t, s) (both checks at slot s, one window), Dp(t, s) (one check at s, both at s+1, corrected at s+1: a fault
        between the two checks' interactions in cycle s, one window, or a data error with one detection hidden by a
        measurement error, two windows) and I (isolated deviation, no correction)."""
        tr = self.tr
        ev = tr.ev
        self.events = []
        self.pairs = {}
        for t in range(len(tr.data)):
            ks = self.keys_of[t]
            if len(ks) != 2:
                continue
            self.pairs[frozenset(ks)] = t
            E = ev.get(t, [])
            for s in self.aslots:
                hi = min(self.inst[(k, s)]['inter'][t] for k in ks)
                if s == 0:
                    lo = max((prep_last[k]['inter'].get(t, -1e9) for k in ks if k in prep_last), default=-1e9)
                else:
                    lo = max(self.inst[(k, s - 1)]['inter'][t] for k in ks)
                sd = defaultdict(float); R = 0.0
                for e in E:
                    tau = float(e[0])
                    if lo < tau < hi and e[2] > 0:
                        seg = self.segs_between(t, tau, self.slot_tick[s])
                        sd[(seg,) if seg else ()] += 2.0 * float(e[2]); R += 2.0 * float(e[2])
                if R > 0:
                    self.events.append(dict(kind='D', t=t, s=s, pattern=frozenset((k, s) for k in ks), rate=R,
                                            segdist=dict(sd)))
                nxt = s + 1
                if not (nxt < self.nslot and nxt in self.aslots):
                    continue
                s2 = self.segs_between(t, self.slot_tick[s], self.slot_tick[nxt])
                for ka in ks:
                    kb = [k for k in ks if k != ka][0]
                    sd = defaultdict(float); R = 0.0
                    a, b = self.inst[(kb, s)]['inter'][t], self.inst[(ka, s)]['inter'][t]
                    for e in E:
                        tau = float(e[0])
                        if a < tau < b and e[2] > 0:
                            # between the interactions: only ka sees it at slot s, no CC before slot s+1 except s2
                            sd[(s2,) if s2 else ()] += 2.0 * float(e[2]); R += 2.0 * float(e[2])
                        elif lo < tau < hi and e[2] > 0:
                            # kb's detection hidden by a measurement error: windows (tau, s) and (s, s+1)
                            s1 = self.segs_between(t, tau, self.slot_tick[s])
                            w = 2.0 * float(e[2]) * self.p_meas
                            sd[tuple(x for x in (s1, s2) if x)] += w; R += w
                    if R > 0:
                        pat = frozenset([(ka, s), (ks[0], nxt), (ks[1], nxt)])
                        self.events.append(dict(kind='Dp', t=t, s=s, pattern=pat, rate=R, segdist=dict(sd)))
        for k in self.xkeys:
            for s in range(self.nslot):
                self.events.append(dict(kind='I', t=-1, s=s, pattern=frozenset([(k, s)]), rate=self.p_meas,
                                        segdist={(): 1.0}))
        self.col = {idx: r for idx, tk, r, q, t in tr.cc}
        self.ncol = len(set(self.col.values()))
        self.by_elem = defaultdict(list)
        for j, e in enumerate(self.events):
            for x in e['pattern']:
                self.by_elem[x].append(j)
        self.xdet = {}
        for k in self.xkeys:
            for s, d in enumerate(self.det_x[k]):
                self.xdet[d] = (k, s)
        self.xdet_ids = np.array(sorted(self.xdet), dtype=np.int64)
        self.adet = np.array(sorted(self.det_x[k][s] for k in self.xkeys for s in self.aslots), dtype=np.int64)

    # ------------------------------------------------------------------ per row
    def activity(self, D):
        if getattr(self, 'two', False):
            return self._activity_two(D)
        return self._activity_a(D)

    def _activity_two(self, D):
        """RC acted: at some RC slot the deviating X checks are exactly the two checks of a qutrit 3, 4 or 5"""
        D = np.asarray(D)
        one = D.ndim == 1
        D2 = D[None, :] if one else D
        act = np.zeros(D2.shape[0], dtype=bool)
        for s in self.aslots:
            dev = np.stack([D2[:, self.det_x[k][s]] != 0 for k in self.xkeys], axis=1)
            nd = dev.sum(axis=1)
            for pk in self.pairs:
                cols = [self.xkeys.index(k) for k in pk]
                act |= (nd == 2) & dev[:, cols[0]] & dev[:, cols[1]]
        return bool(act[0]) if one else act

    def _activity_a(self, D):
        """rows with an X-check deviation at a mode-A slot (RC acted)"""
        D = np.asarray(D)
        if D.ndim == 1:
            return bool(D[self.adet].any())
        return D[:, self.adet].any(axis=1)

    def obs(self, D_row):
        f = self.xdet_ids[D_row[self.xdet_ids] != 0]
        return frozenset(self.xdet[int(d)] for d in f)

    def explain(self, D_row, maxev=2):
        """explanations of the X-check deviation set: list of (weight, [event index, ...])"""
        O = self.obs(D_row)
        if not O:
            return [(1.0, [])]
        cand = set()
        for x in O:
            cand.update(self.by_elem.get(x, ()))
        cand = [j for j in cand if self.events[j]['pattern'] <= O]
        out = []
        for j in cand:
            if self.events[j]['pattern'] == O:
                out.append((self.events[j]['rate'], [j]))
        for m in range(2, maxev + 1):
            for cmb in combinations(cand, m):
                pats = [self.events[j]['pattern'] for j in cmb]
                if sum(len(x) for x in pats) != len(O) or frozenset().union(*pats) != O:
                    continue
                w = 1.0
                for j in cmb:
                    w *= self.events[j]['rate']
                out.append((w, list(cmb)))
        return out

    WIN = {'D': 1, 'M': 1, 'Mc': 1, 'Dm': 2, 'Dw': 2, 'Dp': 1, 'I': 0, 'MC': 9}

    def fatal_frac(self, evs):
        """probability that the flipped dephasing segments of these events add up to the full column (a Z-bar error
        the outer code cannot see), averaged over the creation-time mixtures"""
        dists = []
        for j in evs:
            sd = self.events[j]['segdist']
            z = sum(sd.values())
            dists.append([(segs, v / z) for segs, v in sd.items()])
        full = (1 << self.ncol) - 1
        tot = 0.0
        for combo in _product(dists):
            segs = [sg for segs_, _ in combo for sg in segs_]
            pw = 1.0
            for _, v in combo:
                pw *= v
            masks = []
            for sg in segs:
                m = 0
                for i in sg:
                    m ^= 1 << self.col[i]
                masks.append(m)
            n = len(masks)
            if n == 0:
                continue
            hit = 0
            for sub in range(1, 1 << n):
                m = 0
                for j in range(n):
                    if sub >> j & 1:
                        m ^= masks[j]
                if m == full:
                    hit += 1
            tot += pw * hit / (1 << n)
        return tot

    def assess(self, D_row):
        key = tuple(int(d) for d in self.xdet_ids[D_row[self.xdet_ids] != 0])
        c = self._acache.get(key) if hasattr(self, '_acache') else None
        if c is not None:
            return c
        if not hasattr(self, '_acache'):
            self._acache = {}
        r = self._assess(D_row)
        if len(self._acache) < 200000:
            self._acache[key] = r
        return r

    def _assess(self, D_row):
        """(accepted, est_cat, explanations) of a row with RC activity: accepted when the best explanation has at
        most two dephasing windows (Dm, Dw count two) and no mid-cycle (MC) explanation carries more than 1e-3 of
        the posterior; est_cat = posterior probability of a full-column (Z-bar) outcome plus the MC weight."""
        H = self.explain(D_row, maxev=3)
        tot = sum(w for w, _ in H)
        if tot <= 0:
            return False, 1.0, H
        best = max(H, key=lambda h: h[0])[1]
        if sum(self.WIN[self.events[j]['kind']] for j in best) > 2:
            return False, 1.0, H
        ni = defaultdict(int)
        for j in best:
            if self.events[j]['kind'] == 'I':
                for (k, s_) in self.events[j]['pattern']:
                    ni[k] += 1
        if any(v > 1 for v in ni.values()):
            return False, 1.0, H
        pmc = sum(w for w, evs in H if any(self.events[j]['kind'] == 'MC' for j in evs)) / tot
        if pmc > 1e-3:
            return False, 1.0, H
        est = pmc
        for w, evs in H:
            if any(self.events[j]['kind'] == 'MC' for j in evs):
                continue
            est += (w / tot) * self.fatal_frac(evs)
        return True, est, [h for h in H if not any(self.events[j]['kind'] == 'MC' for j in h[1])]

    def ztl2(self, D):
        D = np.asarray(D, dtype=np.uint8)
        ok = np.ones(D.shape[0], dtype=bool)
        for k, ds in self.det_z.items():
            if len(ds) >= 2:
                ok &= D[:, ds].sum(axis=1) < 2
        return ok

    def accept_x(self, D):
        """X-side acceptance of rows with RC activity (assess)"""
        D = np.asarray(D, dtype=np.uint8)
        return np.array([self.assess(D[i])[0] for i in range(D.shape[0])], dtype=bool)

    def residual(self, D_row, H):
        """catalyst deviations left for the 2-fault transient model: Z-check deviations and the X-check deviations
        that the best explanation calls isolated (I)"""
        best = max(H, key=lambda h: h[0])[1] if H else []
        res = set()
        for j in best:
            if self.events[j]['kind'] == 'I':
                res |= self.events[j]['pattern']
        for k, ds in self.det_z.items():
            for s_, d in enumerate(ds):
                if D_row[d]:
                    res.add((k, s_))
        return frozenset(res)

    def extras(self, D_row, outcome_sigs, te=None):
        """Z-sector extras of an RC row: list of (dets int64 array, t label, w nats, x odds); outcome_sigs maps a
        tuple of segments to [(nodes, tl, weight)] (TransientExtras._outcome_sigs).  te: callable(pattern) -> the
        2-fault transient extras of a residual pattern; the result holds both sets and their products."""
        ok, est, H = self.assess(D_row)
        tot = sum(w for w, _ in H)
        if tot <= 0:
            return []
        key = tuple(int(d) for d in self.xdet_ids[D_row[self.xdet_ids] != 0])
        if not hasattr(self, '_xcache'):
            self._xcache = {}
        rc = self._xcache.get(key)
        if rc is None:
            rc = self._rc_outcomes(H, tot, outcome_sigs)
            if len(self._xcache) < 200000:
                self._xcache[key] = rc
        return self._combine(rc, D_row, H, te)

    def _rc_outcomes(self, H, tot, outcome_sigs):
        acc = defaultdict(float)
        for w, evs in H:
            pc = w / tot
            # mixture over the creation-time segment of each event, independent flips per segment
            dists = []
            for j in evs:
                sd = self.events[j]['segdist']
                z = sum(sd.values())
                dists.append([(segs, v / z) for segs, v in sd.items()])
            for combo in _product(dists):
                segs = tuple(s for segs_, _ in combo for s in segs_)
                pw = pc
                for _, v in combo:
                    pw *= v
                if not segs:
                    continue
                for nodes, tl, wt in outcome_sigs(segs):
                    if not nodes and tl == 0:
                        continue
                    acc[(nodes, tl)] += pw * wt
        return [(nodes, tl, p) for (nodes, tl), p in acc.items()]

    def _combine(self, rc, D_row, H, te):
        if te is not None:
            tx = []
            for d, tl, w, x in te(self.residual(D_row, H)):
                tx.append((frozenset(int(v) for v in d), tl, x / (1 + x)))
            prod = defaultdict(float)
            for nodes, tl, p in rc:
                prod[(nodes, tl)] += p
            for nodes, tl, p in tx:
                prod[(nodes, tl)] += p
            for n1, t1, p1 in rc:
                for n2, t2, p2 in tx:
                    prod[(n1 ^ n2, t1 ^ t2)] += p1 * p2
            rc = [(nodes, tl, p) for (nodes, tl), p in prod.items() if nodes or tl]
        out = []
        for nodes, tl, p in rc:
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            out.append((np.array(sorted(nodes), dtype=np.int64), tl, math.log((1 - p) / p), p / (1 - p)))
        return out


def _product(dists):
    if not dists:
        yield []
        return
    for head in dists[0]:
        for rest in _product(dists[1:]):
            yield [head] + rest
