"""Catalyst transients (main session, 2026-10-04).  Copy by agent R7H_transients: table(allow_repeat=True) keeps
configurations that one check series sees in two or more slots (TL2 accepts them when all but one detection is masked).


Two faults on the catalyst data can leave a catalyst error that lives only between them: a fault P on data qutrit t1
and a later fault Q on t1 (Q completes P to the identity) or on a partner qutrit t2 (P Q is a weight-2 stabilizer).
While the error lives, every CC layer that targets t1 conjugates it with the branch bit of its control, so the
catalyst checks that see it (at most once per series, else the rule TL2 rejects the shot) reveal the parity of the
branch bits of the layers in between, and the acceptance (the cancellation by Q) reveals the parity of the remaining
layers.  Revealing a parity dephases the outer code: Z on the controls of those layers, each segment independently
with probability 1/2.  The outer decoder never sees the catalyst, so these correlated column-Z errors are missing from
its model (cat_z = 0).  With one catalyst check per CC group the layers of two groups (six column bits of nine) can
fall into one transient, and the decoder then picks the complementary string: a two-fault logical failure.

This module computes, from the PIR, the probability of every transient by its catalyst deviation pattern (set of
(check key, slot) pairs that see it) and its dephasing segments, the outer Z-sector signature of each segment, and
for every accepted shot the extra decoding mechanisms implied by its observed deviation pattern (Bayes with the
empirical single-check deviation frequencies).  post/liftgap_t.py decodes with them.

    tr = Transients(pir_path)
    tab = tr.table()                                  # {pattern: {segments: prob}}
"""
import json
import math
import os
import sys
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

NOISE_T = ('TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')
TWO_T = ('TCZ', 'TCZI', 'TSUM', 'TSUMI')


class Transients:
    def __init__(self, pir_path):
        self.pir = pir_path
        tick = -1
        data = []
        pend = None
        anc_int = defaultdict(list)       # ancilla qutrit -> [(tick, data qutrit)] since its last measurement
        inst = []                         # check instances
        cc = []                           # (idx, tick, r, q, t)
        ev = defaultdict(list)            # data qutrit -> [(time, xper, zper, mper)]
        final_tick = None
        meas_ticks = defaultdict(set)     # data qutrit -> ticks where it is measured
        lines = open(pir_path).read().splitlines()
        # first pass: data measurement ticks (final readout)
        for line in lines:
            f = line.split()
            if not f or f[0].startswith('#'):
                continue
            if f[0] == 'TICK':
                tick += 1
                continue
            if f[0] == 'CATALYST':
                data = [int(x) for x in f[4:] if not x.startswith('init')]
            if f[0] in ('TM', 'TMX') and data:
                for x in f[1:]:
                    if int(x) in data:
                        meas_ticks[int(x)].add(tick)
        dset = set(data)
        self.data = data
        self.pos = {q: j for j, q in enumerate(data)}
        tick = -1
        for line in lines:
            f = line.split()
            if not f or f[0].startswith('#'):
                continue
            op = f[0]
            if op == 'TICK':
                tick += 1
                continue
            if op == 'QLINK_CAT':
                typ = f[2]
                terms = {int(x.split(':')[0]): int(x.split(':')[1]) for x in f[3:]}
                pend = (f[1], typ, terms)
                continue
            if op == 'QLINK_FINAL':
                final_tick = tick
                continue
            if op in ('TM', 'TMX'):
                for x in f[1:]:
                    a = int(x)
                    if a in dset:
                        continue
                    if pend is not None:
                        grp, typ, terms = pend
                        inter = {}
                        for (tk, dq) in anc_int[a]:
                            inter[self.pos[dq]] = tk
                        inst.append(dict(group=grp, key=(typ, tuple(sorted(terms))), coef=terms, tick=tick, inter=inter))
                        pend = None
                    anc_int[a] = []
                continue
            if op in ('TR', 'TRX'):
                for x in f[1:]:
                    anc_int[int(x)] = []
                continue
            if op in TWO_T:
                tg = [int(x) for x in f[1:]]
                for i in range(0, len(tg), 2):
                    a, b = tg[i], tg[i + 1]
                    if a in dset and b not in dset:
                        anc_int[b].append((tick, a))
                    elif b in dset and a not in dset:
                        anc_int[a].append((tick, b))
                continue
            if op == 'CC':
                tg = [int(x) for x in f[1:]]
                for i in range(0, len(tg), 3):
                    cc.append((len(cc), tick, tg[i], tg[i + 1], self.pos[tg[i + 2]]))
                continue
            if op in NOISE_T:
                r = float(f[1])
                tg = [int(x) for x in f[2:]]
                if op == 'TDEP1':
                    for q in tg:
                        if q in dset:
                            ev[self.pos[q]].append((self._time(tick, q, meas_ticks), r / 8, r / 8, r / 8))
                elif op == 'TDEP2':
                    for i in range(0, len(tg), 2):
                        for q in tg[i:i + 2]:
                            if q in dset:
                                u = 9 * r / 80
                                ev[self.pos[q]].append((tick + 0.5, u, u, u))
                elif op == 'HDEP2':
                    for i in range(0, len(tg), 2):
                        q = tg[i + 1]
                        if q in dset:
                            u = 4 * r / 35
                            ev[self.pos[q]].append((tick + 0.5, u, u, u))
                elif op in ('TXERR', 'TZERR'):
                    for q in tg:
                        if q in dset:
                            t_ = self._time(tick, q, meas_ticks)
                            # a data qutrit is measured only in the final readout, after a Fourier gate: there an
                            # X error of the measured frame is a Z error of the standard frame
                            xz = (op == 'TXERR') ^ (tick in meas_ticks[q])
                            ev[self.pos[q]].append((t_, r / 2 if xz else 0.0, 0.0 if xz else r / 2, 0.0))
        self.cc = cc
        self.ev = {t: np.array(sorted(v)) for t, v in ev.items()}
        # final readout: X-type checks of the final string (rows of H_X), seen at the readout tick
        meta = json.load(open(pir_path[:-4] + '.meta.json'))['meta']['catalyst']
        HX = np.array(meta['HX']) % 3
        for h in HX:
            terms = {int(j): int(h[j]) for j in np.flatnonzero(h)}
            inst.append(dict(group='final', key=('X', tuple(sorted(terms))), coef=terms, tick=final_tick,
                             inter={j: final_tick for j in terms}))
        # stages and slots (slot = index in the series of PASS / FINAL instances, as post/softcat.py orders them)
        prep_groups = sorted(set(i['group'] for i in inst if i['group'] != 'final'),
                             key=lambda g: min(x['tick'] for x in inst if x['group'] == g))
        # the catalyst preparation cycles are the groups before the first CC
        cc0 = min(t for _, t, _, _, _ in cc)
        for i in inst:
            i['stage'] = 'final' if i['group'] == 'final' else ('prep' if i['tick'] < cc0 else 'pass')
        series = defaultdict(list)
        for i in inst:
            if i['stage'] != 'prep':
                series[i['key']].append(i)
        for k, lst in series.items():
            lst.sort(key=lambda x: x['tick'])
            for s, i in enumerate(lst):
                i['slot'] = s
        for i in inst:
            if i['stage'] == 'prep':
                i['slot'] = -1
        self.inst = inst
        self.series = dict(series)
        # weight-2 stabilizers: partners per error type ('X' errors are cancelled by X-type stabilizers)
        HZ = np.array(meta.get('HZ', []))
        self.partner = {'X': {}, 'Z': {}}
        for typ, H in (('X', HX), ('Z', HZ)):
            for h in H % 3 if len(H) else []:
                nz = np.flatnonzero(h)
                if len(nz) == 2:
                    a, b = int(nz[0]), int(nz[1])
                    self.partner[typ].setdefault(a, []).append(b)
                    self.partner[typ].setdefault(b, []).append(a)

    @staticmethod
    def _time(tick, q, meas_ticks):
        # gate and reset noise act after the gates of the tick, measurement noise before the measurement
        return tick - 0.25 if tick in meas_ticks.get(q, ()) else tick + 0.5

    def table(self, verbose=False, allow_repeat=False, max_seen=4):
        """{pattern: {segments: probability}}; pattern = frozenset of (check key, slot); segments = tuple of tuples of
        CC indices (the parities revealed, in time order).  Configurations that a strict detector would reject
        (preparation checks, final X-type readout) or that a series sees twice (TL2) are left out, and so are those
        without a CC layer between the faults (no dephasing)."""
        T = defaultdict(lambda: defaultdict(float))
        cc_by_t = defaultdict(list)
        for idx, tk, r, q, t in self.cc:
            cc_by_t[t].append((tk, idx))
        n_conf = 0
        for t1 in range(len(self.data)):
            E1 = self.ev.get(t1)
            if E1 is None:
                continue
            cct = np.array([tk for tk, _ in sorted(cc_by_t[t1])], dtype=float)
            cci = [i for _, i in sorted(cc_by_t[t1])]
            opts = [(t1, 'same')]
            for typ in ('X', 'Z'):
                for t2 in self.partner[typ].get(t1, []):
                    opts.append((t2, typ))
            for t2, kind in opts:
                E2 = self.ev.get(t2)
                if E2 is None:
                    continue
                # instances of checks that contain t1 (and their interaction times with t1 and t2)
                rel = [i for i in self.inst if t1 in i['inter'] or (kind != 'same' and t2 in i['inter'])]
                for e1 in E1:
                    tau1 = e1[0]
                    later = E2[E2[:, 0] > tau1]
                    if not len(later):
                        continue
                    for e2 in later:
                        tau2 = e2[0]
                        sel = (cct > tau1) & (cct < tau2)
                        if not sel.any():
                            continue
                        classes = []
                        if kind == 'same':
                            classes = [('XO', 4 * e1[1] * e2[1]), ('ZO', 4 * e1[2] * e2[2]), ('MX', 8 * e1[3] * e2[3])]
                        elif kind == 'X':
                            classes = [('XO', 4 * e1[1] * e2[1])]
                        else:
                            classes = [('ZO', 4 * e1[2] * e2[2])]
                        for cls, pr in classes:
                            if pr <= 0:
                                continue
                            types = {'XO': ('Z',), 'ZO': ('X',), 'MX': ('Z', 'X')}[cls]
                            seen = []
                            bad = False
                            for i in rel:
                                if i['key'][0] not in types:
                                    continue
                                a = (i['inter'].get(t1, -1e9) > tau1) if t1 in i['inter'] else False
                                if kind == 'same':
                                    v = (t1 in i['inter']) and (tau1 < i['inter'][t1] < tau2)
                                else:
                                    b = (i['inter'].get(t2, -1e9) > tau2) if t2 in i['inter'] else False
                                    v = a != b
                                if v:
                                    if i['stage'] == 'prep' or (i['stage'] == 'final' and i['key'][0] == 'X'):
                                        bad = True
                                        break
                                    seen.append(i)
                            if bad or not seen:
                                continue
                            keys = [i['key'] for i in seen]
                            if len(set(keys)) != len(keys) and not allow_repeat:
                                continue        # a series deviates twice: TL2 rejects
                            if len(seen) > max_seen:
                                continue        # (agent R7H) more detections than the masking model takes
                            pattern = frozenset((i['key'], i['slot']) for i in seen)
                            # revealed parities: one per distinct detection tick, the last one by the cancellation
                            dt = sorted(set(i['tick'] for i in seen))
                            bounds = [tau1] + dt + [tau2]
                            segs = []
                            for a_, b_ in zip(bounds[:-1], bounds[1:]):
                                s_ = tuple(cci[j] for j in np.flatnonzero((cct > a_) & (cct < b_)))
                                segs.append(s_)
                            segs = tuple(s for s in segs if s)
                            if not segs:
                                continue
                            T[pattern][segs] += pr
                            n_conf += 1
        if verbose:
            print('transients: %d configurations, %d patterns, total probability %.3g'
                  % (n_conf, len(T), sum(sum(v.values()) for v in T.values())))
        return {k: dict(v) for k, v in T.items()}


def outcomes(segs):
    """Dephasing outcomes of a transient with independent segments: list of (set of CC indices, weight)."""
    n = len(segs)
    out = []
    for m in range(1, 1 << n):
        s = set()
        for j in range(n):
            if m >> j & 1:
                s ^= set(segs[j])
        out.append((frozenset(s), 1.0 / (1 << n)))
    return out


def cc_signatures(pir_path, lam_soft, tref='g1'):
    """Z-sector mirror signature of Z on the control of every CC op (in PIR order): list of (dets, obs)."""
    import stim
    from post.mirror import build_mirror
    CZ = 0.01234567
    m = build_mirror(pir_path, 'Z', cat_z=CZ, reject_windows=None, lam_det=True, window=False, tref=tref,
                     lam_soft=lam_soft, rej_mode='drop')
    circ = m.circuit.flattened()
    noise_names = {'X_ERROR', 'Y_ERROR', 'Z_ERROR', 'DEPOLARIZE1', 'DEPOLARIZE2', 'PAULI_CHANNEL_1', 'PAULI_CHANNEL_2',
                   'E', 'CORRELATED_ERROR', 'ELSE_CORRELATED_ERROR', 'HERALDED_ERASE', 'HERALDED_PAULI_CHANNEL_1'}
    base = []
    inj = []
    for ins in circ:
        nm = ins.name
        if nm == 'Z_ERROR' and abs(ins.gate_args_copy()[0] - CZ) < 1e-12:
            for t in ins.targets_copy():
                inj.append((len(base), t.value))
            base.append(('INJ', ins))
            continue
        if nm in noise_names:
            continue
        if nm in ('M', 'MX', 'MY', 'MR', 'MRX', 'MRY', 'MPP') and ins.gate_args_copy():
            base.append(('OP', stim.CircuitInstruction(nm, ins.targets_copy())))
            continue
        base.append(('OP', ins))
    sigs = []
    for (pos, q) in inj:
        c = stim.Circuit()
        for j, (kind, ins) in enumerate(base):
            if kind == 'INJ':
                if j == pos:
                    c.append('Z_ERROR', [q], 1.0)
                continue
            c.append(ins)
        s = c.compile_detector_sampler(seed=1).sample(1, append_observables=True)[0]
        nd = c.num_detectors
        sigs.append((frozenset(np.flatnonzero(s[:nd]).tolist()), int(s[nd]) if len(s) > nd else 0))
    return sigs, m
