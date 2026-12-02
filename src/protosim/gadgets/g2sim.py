"""G2 test harness: a mock of the spec Sec. 8 builder and a batched qutrit Pauli-frame simulator.

This is NOT the protosim engine. It exists so that G2 can test the catalyst gadgets independently of
agent E (and later cross-check E's engine). It handles qutrit Clifford circuits without CC layers:
frames only, no Q. Every measurement record = ideal value + frame flip with ideal value 0, except that
with gauge=True every reset inserts a random stabilizer of the reset state (Z^c after TR, X^c after TRX),
which reproduces the random ideal outcomes of the real circuit (method of thresh steane 'zero'). A
detector that is not deterministic in the real circuit then fires in a noiseless gauge run.

MockCircuit implements the subset of the builder API that gadgets/catalyst.py uses:
  qutrit(name), qubit(name), set_catalyst(code, data_ids, init), op(tick, name, targets, link=None,
  noiseless=False) -> record handles, detector(terms, kind, tags) -> id, rtdec(tick, 'LUT3', table=...,
  syndrome=[[(coef, rec), ...], ...], targets=[...]), offline_block(tick, max_attempts) -> block with
  .op(local_tick, name, targets) and .accept(terms), catlogical(tick, kind, power), meta (dict).
compile(noise) builds the executable program with the SD6 noise pass of spec Sec. 3 (per-interval
liveness, offline blocks as separate local circuits).
"""
import json
import math
import os
import sys
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from luts import LUT  # noqa: E402

T2Q = ('TSUM', 'TSUMI', 'TCZ', 'TCZI')
T1Q = ('TF', 'TFI', 'TX', 'TXI', 'TZ', 'TZI', 'TC', 'TI')
TRES = ('TR', 'TRX')
TMEAS = ('TM', 'TMX')
TOPS = T2Q + T1Q + TRES + TMEAS


class Rec:
    """Opaque record handle; resolved to a global index by MockCircuit.compile."""
    __slots__ = ('key', 'i')

    def __init__(self, key, i):
        self.key, self.i = key, i

    def __repr__(self):
        return 'Rec(%s,%d)' % (self.key, self.i)


def _is_term(x):
    return isinstance(x, (tuple, list)) and len(x) == 2 and isinstance(x[1], Rec) and isinstance(x[0], (int, np.integer))


def _is_form(x):
    return isinstance(x, (list, tuple)) and len(x) > 0 and all(_is_term(e) for e in x)


def conv_expr(x, R):
    """Builder-style syndrome expression (as core.ir.norm_expr accepts) -> g2sim tree with record indices."""
    if isinstance(x, Rec):
        return ('r', R(x))
    if isinstance(x, tuple) and len(x) == 2 and isinstance(x[0], str):
        tag, body = x
        if tag in ('MODE', 'MAJ'):
            return ('M', [conv_expr(e, R) for e in body])
        out = []
        for e in body:
            if _is_term(e):
                out.append((int(e[0]), ('r', R(e[1]))))
            else:
                out.append((int(e[0]), conv_expr(e[1], R)))
        return ('L', out)
    if _is_form(x):
        return ('L', [(int(c), ('r', R(r))) for c, r in x])
    if isinstance(x, (list, tuple)) and len(x) and all(_is_form(f) for f in x):
        return ('M', [conv_expr(f, R) for f in x])
    if isinstance(x, (list, tuple)) and len(x) and all(isinstance(g, (list, tuple)) and all(_is_form(f) for f in g) for g in x):
        return ('L', [(1, ('M', [conv_expr(f, R) for f in g])) for g in x])
    raise ValueError('cannot interpret syndrome expression %r' % (x,))


class OfflineBlock:
    def __init__(self, circ, tick, max_attempts, bid):
        self.circ, self.tick, self.max_attempts, self.id = circ, tick, max_attempts, bid
        self.ticks = defaultdict(list)       # local tick -> [(name, targets, recs)]
        self.forms = []
        self.nrec = 0

    def op(self, local_tick, name, targets):
        assert name in TOPS, name
        targets = [int(t) for t in targets]
        recs = []
        if name in TMEAS:
            recs = [Rec(('off', self.id), self.nrec + k) for k in range(len(targets))]
            self.nrec += len(targets)
        self.ticks[local_tick].append((name, targets, recs))
        return recs

    def accept(self, terms):
        self.forms.append([(int(c) % 3, r) for c, r in terms if int(c) % 3])


class MockCircuit:
    def __init__(self):
        self.nq = 0
        self.nt = 0
        self.names = {}
        self.items = defaultdict(list)       # tick -> [('op', ...), ('rtdec', ...), ('catlogical', ...)]
        self.blocks = defaultdict(list)      # tick -> [OfflineBlock]
        self.dets = []
        self.catalyst = None
        self.meta = {}
        self._nmain = 0
        self._nblk = 0

    # allocation
    def qutrit(self, name=''):
        t = self.nt
        self.nt += 1
        self.names[('T', t)] = name
        return t

    def qubit(self, name=''):
        q = self.nq
        self.nq += 1
        self.names[('Q', q)] = name
        return q

    def set_catalyst(self, code, data_ids, init='plus'):
        self.catalyst = dict(code=code, data=list(data_ids), init=init)

    # ops
    def op(self, tick, name, targets, link=None, noiseless=False):
        assert name in TOPS, name
        targets = [int(t) for t in targets]
        recs = []
        if name in TMEAS:
            recs = [Rec(('main', self._nmain), k) for k in range(len(targets))]
            self._nmain += 1
        self.items[tick].append(('op', name, targets, link, noiseless, recs))
        return recs

    def catlogical(self, tick, kind, power=1):
        self.items[tick].append(('catlogical', kind, power))

    def detector(self, terms, kind='T', tags=()):
        mod = 3 if kind == 'T' else 2
        self.dets.append(dict(terms=[(int(c) % mod, r) for c, r in terms if int(c) % mod], kind=kind,
                              tags=tuple(tags)))
        return len(self.dets) - 1

    def rtdec(self, tick, kind, **args):
        """LUT3 only: table, syndrome, targets, and optional require_zero (same semantics as E's builder)."""
        assert kind == 'LUT3'
        assert set(args) <= {'table', 'syndrome', 'targets', 'require_zero'}, args
        self.items[tick].append(('rtdec', kind, args))

    def offline_block(self, tick, max_attempts=50):
        b = OfflineBlock(self, tick, max_attempts, self._nblk)
        self._nblk += 1
        self.blocks[tick].append(b)
        return b

    # ------------------------------------------------------------------------------------ compile
    def compile(self, model='SD6', p=0.0):
        """Executable program: list of steps. Records are numbered in execution order."""
        assert model in ('SD6', 'none')
        ticks = sorted(set(self.items) | set(self.blocks))
        recmap = {}
        nrec = 0
        steps = []                                   # list of (main tick, kind, payload)
        # pass 1: record numbering
        for t in ticks:
            for b in self.blocks.get(t, []):
                for lt in sorted(b.ticks):
                    for name, tg, recs in b.ticks[lt]:
                        for r in recs:
                            recmap[(r.key, r.i)] = nrec
                            nrec += 1
            for it in self.items.get(t, []):
                if it[0] == 'op':
                    for r in it[5]:
                        recmap[(r.key, r.i)] = nrec
                        nrec += 1

        def R(r):
            return recmap[(r.key, r.i)]

        # liveness on the main clock: per qutrit sorted events (tick, kind) with kind 'start'/'end'
        events = defaultdict(list)
        for t in ticks:
            for b in self.blocks.get(t, []):
                outs = set()
                for lt in sorted(b.ticks):
                    for name, tg, recs in b.ticks[lt]:
                        for q in tg:
                            outs.add(q)
                        if name in TMEAS:
                            for q in tg:
                                outs.discard(q)
                for q in outs:                       # alive after the block (output block)
                    events[q].append((t, 0, 'start'))
            for it in self.items.get(t, []):
                if it[0] != 'op':
                    continue
                name, tg = it[1], it[2]
                for q in tg:
                    if name in TRES:
                        events[q].append((t, 1, 'start'))
                    elif name in TMEAS:
                        events[q].append((t, 1, 'end'))
                    else:
                        events[q].append((t, 1, 'use'))
        intervals = defaultdict(list)                # q -> [(start tick, end tick or None)]
        for q, ev in events.items():
            ev.sort()
            cur = None
            for (t, _, k) in ev:
                if k == 'start':
                    if cur is None:
                        cur = t
                elif k == 'end':
                    if cur is not None:
                        intervals[q].append((cur, t))
                    cur = None
                else:
                    if cur is None:
                        cur = t                      # used without reset: alive from first use
            if cur is not None:
                intervals[q].append((cur, None))
        self.intervals = intervals

        def alive(q, t):
            for a, b in intervals.get(q, ()):
                if t >= a and (b is None or t <= b):
                    return True
            return False

        all_q = sorted(intervals)
        loc = 0
        for t in ticks:
            for b in self.blocks.get(t, []):
                blk = self._compile_block(b, R, model, p)
                blk['tick'] = t
                steps.append(('offline', blk))
            acted = set()
            pre, mid, post = [], [], []
            for it in self.items.get(t, []):
                if it[0] == 'op':
                    _, name, tg, link, noiseless, recs = it
                    for q in tg:
                        assert q not in acted, 'qutrit %d used twice in tick %d' % (q, t)
                        acted.add(q)
                    rr = [R(r) for r in recs]
                    if model == 'SD6' and not noiseless:
                        if name in TMEAS:
                            pre.append(('noise', 'TXERR' if name == 'TM' else 'TZERR', p, tg))
                    mid.append(('op', name, tg, link, rr))
                    if model == 'SD6' and not noiseless:
                        if name in T2Q:
                            post.append(('noise', 'TDEP2', p, tg))
                        elif name in T1Q:
                            post.append(('noise', 'TDEP1', p, tg))
                        elif name == 'TR':
                            post.append(('noise', 'TXERR', p, tg))
                        elif name == 'TRX':
                            post.append(('noise', 'TZERR', p, tg))
            idle = [q for q in all_q if q not in acted and alive(q, t)]
            if model == 'SD6' and idle:
                post.append(('noise', 'TDEP1', p, idle))
            tail = []
            for it in self.items.get(t, []):
                if it[0] == 'rtdec':
                    a = it[2]
                    tail.append(('rtdec', a['table'], [conv_expr(e, R) for e in a['syndrome']], list(a['targets']),
                                 [conv_expr(e, R) for e in a.get('require_zero', [])]))
                elif it[0] == 'catlogical':
                    tail.append(('catlogical', it[1], it[2]))
            for s in pre + mid + post + tail:
                steps.append(('main', t, s))
        dets = []
        for d in self.dets:
            dets.append(dict(terms=[(c, R(r)) for c, r in d['terms']], kind=d['kind'], tags=d['tags']))
        prog = Program(self.nt, nrec, steps, dets, self.catalyst, self.meta, R)
        return prog

    def _compile_block(self, b, R, model, p):
        lts = sorted(b.ticks)
        # liveness inside the block: from reset to measurement; outputs alive to the end
        first, last = {}, {}
        for lt in lts:
            for name, tg, recs in b.ticks[lt]:
                for q in tg:
                    first.setdefault(q, lt)
                    if name in TMEAS:
                        last[q] = lt
        bsteps = []
        for lt in lts:
            acted = set()
            pre, mid, post = [], [], []
            for name, tg, recs in b.ticks[lt]:
                for q in tg:
                    assert q not in acted
                    acted.add(q)
                rr = [R(r) for r in recs]
                if model == 'SD6' and name in TMEAS:
                    pre.append(('noise', 'TXERR' if name == 'TM' else 'TZERR', p, tg))
                mid.append(('op', name, tg, None, rr))
                if model == 'SD6':
                    if name in T2Q:
                        post.append(('noise', 'TDEP2', p, tg))
                    elif name in T1Q:
                        post.append(('noise', 'TDEP1', p, tg))
                    elif name == 'TR':
                        post.append(('noise', 'TXERR', p, tg))
                    elif name == 'TRX':
                        post.append(('noise', 'TZERR', p, tg))
            idle = [q for q in first if q not in acted and first[q] < lt and (q not in last or lt < last[q])]
            if model == 'SD6' and idle:
                post.append(('noise', 'TDEP1', p, idle))
            bsteps += pre + mid + post
        forms = [[(c, R(r)) for c, r in f] for f in b.forms]
        qs = sorted(first)
        return dict(id=b.id, steps=bsteps, forms=forms, max_attempts=b.max_attempts, qutrits=qs)


class Program:
    def __init__(self, nt, nrec, steps, dets, catalyst, meta, R):
        self.nt, self.nrec, self.steps, self.dets = nt, nrec, steps, dets
        self.catalyst, self.meta, self.R = catalyst, meta, R
        # fault locations: every (noise step, target or pair), main steps and offline steps
        self.locations = []
        for si, st in enumerate(steps):
            if st[0] == 'main' and st[2][0] == 'noise':
                _, ch, p, tg = st[2]
                self._add_locs(('main', si), ch, tg)
            elif st[0] == 'offline':
                for bi, bs in enumerate(st[1]['steps']):
                    if bs[0] == 'noise':
                        self._add_locs(('off', si, bi), bs[1], bs[3])

    def _add_locs(self, where, ch, tg):
        if ch == 'TDEP2':
            for k in range(0, len(tg), 2):
                self.locations.append((where, ch, (tg[k], tg[k + 1])))
        else:
            for q in tg:
                self.locations.append((where, ch, (q,)))

    def count_noise(self):
        c = defaultdict(int)
        for where, ch, tg in self.locations:
            c[ch] += 1
        return dict(c)


# ----------------------------------------------------------------------------------------- simulator

def eval_expr(e, rec, mod=3):
    """Vectorised value of a syndrome expression: a linear form [(coef, rec index), ...] or a tree
    ('r', i) / ('L', [(coef, sub), ...]) / ('M', [sub, ...]) (mode, ties to the last tied value)."""
    S = rec.shape[0]
    if isinstance(e, list):
        v = np.zeros(S, dtype=np.int64)
        for c, r in e:
            v += c * rec[:, r]
        return v % mod
    tag = e[0]
    if tag == 'r':
        return rec[:, e[1]].astype(np.int64) % mod
    if tag == 'L':
        v = np.zeros(S, dtype=np.int64)
        for c, sub in e[1]:
            v += c * eval_expr(sub, rec, mod)
        return v % mod
    if tag == 'M':
        vals = np.stack([eval_expr(sub, rec, mod) for sub in e[1]], axis=1)
        cnt = np.stack([(vals == v).sum(axis=1) for v in range(mod)], axis=1)
        best = cnt.max(axis=1, keepdims=True)
        tied = cnt == best
        out = np.full(S, -1, dtype=np.int64)
        for j in range(vals.shape[1] - 1, -1, -1):
            ok = (out < 0) & tied[np.arange(S), vals[:, j]]
            out[ok] = vals[ok, j]
        return out
    raise ValueError(e)


_P1 = [(a, b) for a in range(3) for b in range(3) if (a, b) != (0, 0)]
_P2 = [(a, b, c, d) for a in range(3) for b in range(3) for c in range(3) for d in range(3)
       if (a, b, c, d) != (0, 0, 0, 0)]
P1 = np.array(_P1, dtype=np.int8)
P2 = np.array(_P2, dtype=np.int8)


def channel_paulis(ch):
    """List of Paulis of a channel: one-qutrit (x, z) or two-qutrit (x1, z1, x2, z2), equal weights."""
    if ch == 'TDEP1':
        return _P1
    if ch == 'TDEP2':
        return _P2
    if ch == 'TXERR':
        return [(1, 0), (2, 0)]
    if ch == 'TZERR':
        return [(0, 1), (0, 2)]
    raise ValueError(ch)


class FrameSim:
    """Batched qutrit Pauli-frame simulation of a Program.

    run(shots, p_scale=1.0, gauge=False, seed=0, fault=None, noise=True) returns a dict with
    records (shots, nrec) int8, dets (shots, ndet) int8, x, z final frames (shots, nt) int8, attempts
    per offline block (shots, nblocks) and 'flagged' (offline block exceeded max attempts).
    fault = (location index, pauli tuple) injects one Pauli at one location (offline blocks: first
    attempt only) and disables random noise."""

    def __init__(self, prog):
        self.prog = prog
        self.luts = {}
        cat = prog.catalyst or {}
        self.catdata = set(cat.get('data', []))

    def _lut(self, path):
        if path not in self.luts:
            self.luts[path] = LUT(path)
        return self.luts[path]

    def run(self, shots, gauge=False, seed=0, fault=None, noise=True, faults=None):
        """faults: list of (location index, pauli) with one entry per shot (shot i gets fault i); random
        noise is then off. fault: one (location, pauli) applied to every shot."""
        prog = self.prog
        rng = np.random.default_rng(seed)
        if faults is not None:
            shots = len(faults)
        elif fault is not None:
            faults = [fault] * shots
        S = shots
        x = np.zeros((S, prog.nt), dtype=np.int8)
        z = np.zeros((S, prog.nt), dtype=np.int8)
        rec = np.zeros((S, prog.nrec), dtype=np.int8)
        noff = sum(1 for st in prog.steps if st[0] == 'offline')
        attempts = np.zeros((S, noff), dtype=np.int32)
        flagged = np.zeros(S, dtype=bool)
        use_noise = noise and faults is None
        fmap = {}                       # step key -> list of (shot, targets, pauli)
        if faults is not None:
            for sh, (li, pauli) in enumerate(faults):
                where, ch, tg = prog.locations[li]
                fmap.setdefault(where, []).append((sh, tg, pauli))
        oi = 0
        for si, st in enumerate(prog.steps):
            if st[0] == 'offline':
                blk = st[1]
                active = np.arange(S)
                for att in range(blk['max_attempts']):
                    if len(active) == 0:
                        break
                    xs, zs, rs = x[active], z[active], rec[active]
                    pos = {int(s): k for k, s in enumerate(active)}
                    for bi, bs in enumerate(blk['steps']):
                        f_here = None
                        if att == 0 and ('off', si, bi) in fmap:
                            f_here = [(pos[sh], tg, pa) for sh, tg, pa in fmap[('off', si, bi)] if sh in pos]
                        self._step(bs, xs, zs, rs, rng, gauge, use_noise, f_here)
                    x[active], z[active], rec[active] = xs, zs, rs
                    attempts[active, oi] += 1
                    ok = np.ones(len(active), dtype=bool)
                    for form in blk['forms']:
                        v = np.zeros(len(active), dtype=np.int64)
                        for c, r in form:
                            v += c * rs[:, r]
                        ok &= (v % 3) == 0
                    active = active[~ok]
                flagged[active] = True
                oi += 1
                continue
            _, t, item = st
            self._step(item, x, z, rec, rng, gauge, use_noise, fmap.get(('main', si)))
        dets = np.zeros((S, len(prog.dets)), dtype=np.int8)
        for k, d in enumerate(prog.dets):
            mod = 3 if d['kind'] == 'T' else 2
            v = np.zeros(S, dtype=np.int64)
            for c, r in d['terms']:
                v += c * rec[:, r]
            dets[:, k] = v % mod
        return dict(records=rec, dets=dets, x=x, z=z, attempts=attempts, flagged=flagged)

    def _step(self, item, x, z, rec, rng, gauge, use_noise, f_here):
        kind = item[0]
        if kind == 'op':
            _, name, tg, link, rr = item
            if name in ('TX', 'TXI', 'TZ', 'TZI'):
                # ideal Paulis: on catalyst data they act on Q (not tracked here), elsewhere on the frame
                others = [q for q in tg if q not in self.catdata]
                if others:
                    q = np.array(others)
                    if name in ('TX', 'TXI'):
                        x[:, q] = (x[:, q] + (1 if name == 'TX' else 2)) % 3
                    else:
                        z[:, q] = (z[:, q] + (1 if name == 'TZ' else 2)) % 3
                return
            self._op(name, tg, rr, x, z, rec, rng, gauge)
        elif kind == 'noise':
            _, ch, p, tg = item
            if f_here:
                for sh, ftg, pauli in f_here:
                    a = ftg[0]
                    x[sh, a] = (x[sh, a] + pauli[0]) % 3
                    z[sh, a] = (z[sh, a] + pauli[1]) % 3
                    if len(ftg) == 2:
                        b = ftg[1]
                        x[sh, b] = (x[sh, b] + pauli[2]) % 3
                        z[sh, b] = (z[sh, b] + pauli[3]) % 3
            if use_noise and p > 0:
                self._noise(ch, p, tg, x, z, rng)
        elif kind == 'rtdec':
            _, table, forms, targets, req = item
            lut = self._lut(table)
            S = x.shape[0]
            s = np.zeros((S, len(forms)), dtype=np.int64)
            for i, form in enumerate(forms):
                s[:, i] = eval_expr(form, rec)
            corr = lut.corrections(s % 3).astype(np.int8)
            if req:
                cond = np.ones(S, dtype=bool)
                for form in req:
                    cond &= eval_expr(form, rec) == 0
                corr[~cond] = 0
            tg = np.array(targets)
            if lut.corrects == 'X':
                x[:, tg] = (x[:, tg] + corr) % 3
            else:
                z[:, tg] = (z[:, tg] + corr) % 3
        elif kind == 'catlogical':
            pass
        else:
            raise ValueError(kind)

    @staticmethod
    def _op(name, tg, rr, x, z, rec, rng, gauge):
        S = x.shape[0]
        if name in T2Q:
            a = np.array(tg[0::2])
            b = np.array(tg[1::2])
            if name == 'TSUM':
                x[:, b] = (x[:, b] + x[:, a]) % 3
                z[:, a] = (z[:, a] - z[:, b]) % 3
            elif name == 'TSUMI':
                x[:, b] = (x[:, b] - x[:, a]) % 3
                z[:, a] = (z[:, a] + z[:, b]) % 3
            elif name == 'TCZ':
                za = (z[:, a] + x[:, b]) % 3
                zb = (z[:, b] + x[:, a]) % 3
                z[:, a], z[:, b] = za, zb
            elif name == 'TCZI':
                za = (z[:, a] - x[:, b]) % 3
                zb = (z[:, b] - x[:, a]) % 3
                z[:, a], z[:, b] = za, zb
        elif name in T1Q:
            q = np.array(tg)
            if name == 'TF':
                xx = x[:, q].copy()
                x[:, q] = (-z[:, q]) % 3
                z[:, q] = xx
            elif name == 'TFI':
                xx = x[:, q].copy()
                x[:, q] = z[:, q]
                z[:, q] = (-xx) % 3
            elif name == 'TC':
                x[:, q] = (-x[:, q]) % 3
                z[:, q] = (-z[:, q]) % 3
            # TX, TXI, TZ, TZI, TI: ideal Paulis act on the (untracked) ideal state, not on the frame
        elif name in TRES:
            q = np.array(tg)
            x[:, q] = 0
            z[:, q] = 0
            if gauge:
                g = rng.integers(0, 3, size=(S, len(q))).astype(np.int8)
                if name == 'TR':
                    z[:, q] = g
                else:
                    x[:, q] = g
        elif name in TMEAS:
            q = np.array(tg)
            rec[:, np.array(rr)] = x[:, q] if name == 'TM' else z[:, q]
        else:
            raise ValueError(name)

    @staticmethod
    def _noise(ch, p, tg, x, z, rng):
        S = x.shape[0]
        k = len(tg) // 2 if ch == 'TDEP2' else len(tg)
        N = S * k
        mean = N * p
        m = int(mean + 6 * math.sqrt(mean) + 20)
        pos = np.cumsum(rng.geometric(p, size=m)) - 1
        while pos[-1] < N:
            more = np.cumsum(rng.geometric(p, size=m)) + pos[-1]
            pos = np.concatenate([pos, more])
        pos = pos[pos < N]
        if len(pos) == 0:
            return
        shot = pos // k
        j = pos % k
        if ch == 'TDEP2':
            a = np.array(tg[0::2])[j]
            b = np.array(tg[1::2])[j]
            pa = P2[rng.integers(0, 80, size=len(pos))]
            np.add.at(x, (shot, a), pa[:, 0])
            np.add.at(z, (shot, a), pa[:, 1])
            np.add.at(x, (shot, b), pa[:, 2])
            np.add.at(z, (shot, b), pa[:, 3])
            x[shot, a] %= 3
            z[shot, a] %= 3
            x[shot, b] %= 3
            z[shot, b] %= 3
            return
        q = np.array(tg)[j]
        if ch == 'TDEP1':
            pa = P1[rng.integers(0, 8, size=len(pos))]
            np.add.at(x, (shot, q), pa[:, 0])
            np.add.at(z, (shot, q), pa[:, 1])
        elif ch == 'TXERR':
            np.add.at(x, (shot, q), rng.integers(1, 3, size=len(pos)).astype(np.int8))
        elif ch == 'TZERR':
            np.add.at(z, (shot, q), rng.integers(1, 3, size=len(pos)).astype(np.int8))
        x[shot, q] %= 3
        z[shot, q] %= 3
