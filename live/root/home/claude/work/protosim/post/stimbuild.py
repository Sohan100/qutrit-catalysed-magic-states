"""StimBuilder: a qubit-only stand-in for core.ir.Circuit (builder API of spec Sec. 8) that writes stim circuits.

Used by G1 to test qubit-side gadgets in stim (determinism, circuit distance, memory experiments) without the
hybrid engine.  Supported ops: R RX H X Z I CX CZ M MX CQZ CQX.  Noise: 'SD6' (spec Sec. 3 qubit part) or None.
Liveness per interval: a qubit is live from a reset to the next measurement (and to the end of the circuit if it
is never measured again); live qubits not acted on in a tick get idle noise.

Record handles are opaque objects resolved when the circuit is built, so ops may be added in any tick order.
Observables: ``observable(idx, recs=[...])`` (measurement records) and ``observable_pauli(idx, tick, paulis)``
(a non-destructive Pauli-target OBSERVABLE_INCLUDE placed after the ops and noise of ``tick``).
"""
from collections import defaultdict

import stim


class Rec:
    __slots__ = ('tick', 'seq', 'pos', 'index')

    def __init__(self, tick, seq, pos):
        self.tick, self.seq, self.pos, self.index = tick, seq, pos, None

    def __repr__(self):
        return 'Rec(t=%d,i=%s)' % (self.tick, self.index)


ONE_Q = {'H', 'X', 'Z', 'I'}
TWO_Q = {'CX', 'CZ'}
MEAS = {'M', 'MX'}
RESET = {'R', 'RX'}
FEEDBACK = {'CQZ', 'CQX'}


class StimBuilder:
    def __init__(self, noise='SD6', p=0.0):
        self.noise, self.p = noise, p
        self.names = []
        self.ops = defaultdict(list)     # tick -> [(seq, name, targets, noiseless, recs)]
        self.seq = 0
        self.dets = []                   # (terms, tags, coords)
        self.obs = []                    # ('rec', idx, recs) or ('pauli', idx, tick, paulis)
        self.meta = {}
        self.extra_noise = defaultdict(list)   # tick -> [(stim_gate, args, targets)] applied after the tick's ops

    # ---- builder API
    def qubit(self, name=''):
        self.names.append(name)
        return len(self.names) - 1

    def op(self, tick, name, targets, link=None, noiseless=False):
        targets = list(targets)
        recs = []
        if name in MEAS:
            recs = [Rec(tick, self.seq, i) for i in range(len(targets))]
        self.ops[tick].append((self.seq, name, targets, noiseless, recs))
        self.seq += 1
        return recs

    def detector(self, terms, kind='Q', tags=(), coords=None):
        for coef, r in terms:
            assert coef % 2 == 1, 'qubit detectors take coefficient 1'
        self.dets.append(([r for _, r in terms], tuple(tags), coords))
        return len(self.dets) - 1

    def observable(self, idx, recs):
        self.obs.append(('rec', idx, list(recs)))

    def observable_pauli(self, idx, tick, paulis):
        self.obs.append(('pauli', idx, tick, list(paulis)))

    def rtdec(self, tick, kind, **args):
        self.meta.setdefault('rtdec', []).append((tick, kind))
        return len(self.meta['rtdec']) - 1

    def noiseless_tick(self, tick):
        self.meta.setdefault('noiseless_ticks', set()).add(tick)

    def add_noise(self, tick, gate, arg, targets):
        """extra noise channel (stim gate name) after the ops of ``tick`` (used by mirrors)."""
        self.extra_noise[tick].append((gate, arg, list(targets)))

    # ---- build
    def _intervals(self):
        """per qubit list of (start, end) live intervals; end None = to the end."""
        ev = defaultdict(list)
        for t in sorted(self.ops):
            for seq, name, targets, nl, recs in self.ops[t]:
                if name in RESET:
                    for q in targets:
                        ev[q].append((t, 'R'))
                elif name in MEAS:
                    for q in targets:
                        ev[q].append((t, 'M'))
                elif name in FEEDBACK:
                    continue
                else:
                    tg = targets
                    for q in tg:
                        ev[q].append((t, 'G'))
        iv = {}
        for q, evs in ev.items():
            out = []
            start = None
            for t, k in evs:
                if k == 'R':
                    if start is not None and out and out[-1][1] is None:
                        pass
                    start = t
                elif k == 'M':
                    if start is None:
                        start = t
                    out.append((start, t))
                    start = None
                else:
                    if start is None:
                        start = t
            if start is not None:
                out.append((start, None))
            iv[q] = out
        return iv

    def build(self, tick_marks=False):
        c = stim.Circuit()
        p = self.p
        noisy = self.noise is not None and p > 0
        ticks = sorted(set(self.ops) | set(self.extra_noise) |
                       {o[2] for o in self.obs if o[0] == 'pauli'})
        nrec = 0
        # resolve record indices in execution order
        for t in ticks:
            for seq, name, targets, nl, recs in sorted(self.ops.get(t, []), key=lambda x: x[0]):
                for r in recs:
                    r.index = nrec
                    nrec += 1
        iv = self._intervals() if noisy else {}
        det_after = defaultdict(list)
        for di, (recs, tags, coords) in enumerate(self.dets):
            last = max(r.index for r in recs)
            det_after[last].append(di)
        obs_after = defaultdict(list)
        pauli_after = defaultdict(list)
        for o in self.obs:
            if o[0] == 'rec':
                last = max(r.index for r in o[2])
                obs_after[last].append(o)
            else:
                pauli_after[o[2]].append(o)
        emitted = 0
        cur = 0
        nq = len(self.names)

        def flush_dets(upto):
            nonlocal emitted
            # emit detectors / observables whose last record index < upto
            pass
        for t in ticks:
            acted = set()
            lst = sorted(self.ops.get(t, []), key=lambda x: x[0])
            for seq, name, targets, nl, recs in lst:
                if name in FEEDBACK:
                    continue
                acted.update(targets)
            # noise before measurements
            for seq, name, targets, nl, recs in lst:
                if name in FEEDBACK:
                    # targets: [(rec, q)]
                    for r, q in targets:
                        k = r.index - cur
                        assert k < 0, 'feedback record must come from an earlier op'
                        c.append('CZ' if name == 'CQZ' else 'CX', [stim.target_rec(k), q])
                    continue
                if name in MEAS:
                    if noisy and not nl:
                        c.append('X_ERROR' if name == 'M' else 'Z_ERROR', targets, p)
                    c.append(name, targets)
                    cur += len(targets)
                    # detectors that end here
                    for ridx in range(cur - len(targets), cur):
                        for di in det_after.get(ridx, []):
                            recs, tags, coords = self.dets[di]
                            c.append('DETECTOR', [stim.target_rec(r.index - cur) for r in recs],
                                     list(coords) if coords else [])
                        for o in obs_after.get(ridx, []):
                            c.append('OBSERVABLE_INCLUDE', [stim.target_rec(r.index - cur) for r in o[2]], o[1])
                elif name in RESET:
                    c.append(name, targets)
                    if noisy and not nl:
                        c.append('X_ERROR' if name == 'R' else 'Z_ERROR', targets, p)
                elif name in ONE_Q:
                    if name != 'I':
                        c.append(name, targets)
                    if noisy and not nl:
                        c.append('DEPOLARIZE1', targets, p)
                elif name in TWO_Q:
                    c.append(name, targets)
                    if noisy and not nl:
                        c.append('DEPOLARIZE2', targets, p)
                else:
                    raise ValueError('unsupported op ' + name)
            if noisy:
                alln = all(nl for _, name, _, nl, _ in lst if name not in FEEDBACK) and len(lst) > 0
                if not alln:
                    idle = []
                    for q in range(nq):
                        if q in acted:
                            continue
                        for a, b in iv.get(q, []):
                            if a <= t and (b is None or t <= b):
                                idle.append(q)
                                break
                    if idle:
                        c.append('DEPOLARIZE1', idle, p)
            for gate, arg, tg in self.extra_noise.get(t, []):
                c.append(gate, tg, arg)
            for o in pauli_after.get(t, []):
                tg = []
                for q, P in o[3]:
                    tg.append(stim.target_x(q) if P == 'X' else (stim.target_z(q) if P == 'Z' else stim.target_y(q)))
                c.append('OBSERVABLE_INCLUDE', tg, o[1])
            if tick_marks:
                c.append('TICK')
        return c
