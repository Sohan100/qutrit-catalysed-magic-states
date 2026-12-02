"""protosim IR: builder API, PIR writer and reader, noise passes (spec Sec. 3, 4.6, 8).

Usage (see core/README.md for the full contract):

    from core.ir import Circuit, NoiseModel
    c = Circuit()
    q = c.qubit('col0'); t = c.qutrit('cat0')
    c.set_catalyst(code_dict, [t], init='omega')
    c.set_branches(1); c.branch_qubit(0, q)
    c.op(0, 'RX', [q])
    c.op(1, 'CC', [(0, q, t)])
    ...
    c.write('x.pir', NoiseModel('SD6', 1e-3))

Ticks are absolute integers. Every integer tick from 0 to the last used tick is a time step (an
empty tick is a deliberate wait in which every live qudit idles). Ops of one tick act on disjoint
qudits. Record handles (class Rec) are returned by measurement ops and are used in detectors,
decoders, classical control and offline acceptance conditions; their global indices are fixed
at write time and do not depend on the noise model.
"""
import json
import os
from collections import defaultdict, OrderedDict

import numpy as np

from . import gf3

# ----------------------------------------------------------------------------------------------
# op tables
Q1 = ('H', 'X', 'Z', 'I')
Q2 = ('CX', 'CZ')
QRESET = ('R', 'RX')
QMEAS = ('M', 'MX')
T1 = ('TF', 'TFI', 'TX', 'TXI', 'TZ', 'TZI', 'TC', 'TI')
T2 = ('TSUM', 'TSUMI', 'TCZ', 'TCZI')
TRESET = ('TR', 'TRX')
TMEAS = ('TM', 'TMX')
HYB = ('CC',)
CLASSICAL = ('CQZ', 'CQX')
QUBIT_OPS = Q1 + Q2 + QRESET + QMEAS
QUTRIT_OPS = T1 + T2 + TRESET + TMEAS
ALL_OPS = QUBIT_OPS + QUTRIT_OPS + HYB + CLASSICAL
TPAULI = ('TX', 'TXI', 'TZ', 'TZI')
NOISE_OPS = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')
CANCEL_PAIRS = {('H', 'H'), ('TF', 'TFI'), ('TFI', 'TF')}


def module_of(name):
    if name in QUBIT_OPS:
        return 'Q'
    if name in QUTRIT_OPS:
        return 'T'
    return 'H'


def arity(name):
    if name in Q2 or name in T2:
        return 2
    if name == 'CC':
        return 3
    return 1


class IRError(ValueError):
    pass


# ----------------------------------------------------------------------------------------------
class Rec:
    """Handle of one measurement record. `index` is the global record index (set at write time)."""
    __slots__ = ('uid', 'kind', 'qudit', 'opname', 'index', 'owner')

    def __init__(self, uid, kind, qudit, opname, owner):
        self.uid = uid
        self.kind = kind          # 'Q' (qubit record, Z2) or 'T' (qutrit record, Z3)
        self.qudit = qudit
        self.opname = opname
        self.index = None
        self.owner = owner        # 'main' or an OfflineBlock

    def __repr__(self):
        return 'Rec(%s%d %s q%d%s)' % (self.kind, self.uid, self.opname, self.qudit,
                                      '' if self.index is None else ' #%d' % self.index)


class Op:
    __slots__ = ('name', 'targets', 'link', 'noiseless', 'recs', 'seq')

    def __init__(self, name, targets, link=None, noiseless=False, recs=None, seq=0):
        self.name = name
        self.targets = targets    # tuple of ints, or of pairs (2q), or of triples (CC)
        self.link = link
        self.noiseless = bool(noiseless)
        self.recs = recs
        self.seq = seq

    def qudits(self):
        """List of (module, id) touched."""
        n = self.name
        if n == 'CC':
            out = []
            for (r, q, t) in self.targets:
                out.append(('Q', q))
                out.append(('T', t))
            return out
        m = module_of(n)
        if arity(n) == 2:
            return [(m, a) for pr in self.targets for a in pr]
        return [(m, a) for a in self.targets]

    def flat(self):
        if arity(self.name) == 1:
            return list(self.targets)
        return [a for tup in self.targets for a in tup]

    def __repr__(self):
        return 'Op(%s %s%s)' % (self.name, self.flat(), ' noiseless' if self.noiseless else '')


class NoiseModel:
    """NoiseModel('SD6'|'SI1000'|'NONE', p, resonator='module'|'global')."""

    def __init__(self, name='NONE', p=0.0, resonator='module', merge_1q=False):
        name = name.upper()
        if name not in ('SD6', 'SI1000', 'NONE'):
            raise IRError('unknown noise model %r' % name)
        if resonator not in ('module', 'global'):
            raise IRError('resonator must be module or global')
        self.name = name
        self.p = float(p)
        self.resonator = resonator
        # SI1000 only: merge adjacent sub-ticks that hold only one-qudit gates on disjoint qudits
        # (thresh's production compile, Gidney's SI1000); off by default (not in protosim spec Sec. 3)
        self.merge_1q = bool(merge_1q)

    @property
    def si1000(self):
        return self.name == 'SI1000'

    def __repr__(self):
        return 'NoiseModel(%s, p=%g, resonator=%s%s)' % (self.name, self.p, self.resonator,
                                                      ', merge_1q' if self.merge_1q else '')


# ----------------------------------------------------------------------------------------------
# expressions for decoders: ('r', Rec) | ('L', [(coef, expr), ...]) | ('M', [expr, ...])
def _is_term(x):
    return isinstance(x, (tuple, list)) and len(x) == 2 and isinstance(x[1], Rec) and \
        isinstance(x[0], (int, np.integer))


def _is_form(x):
    return isinstance(x, (list, tuple)) and len(x) > 0 and all(_is_term(e) for e in x)


def norm_expr(x):
    """Normalize a syndrome-digit spec.

    Accepted inputs:
      Rec                                 -> the record value
      [(coef, Rec), ...]                  -> linear form (depth 1)
      [form, form, ...]                   -> mode (majority) of the forms (depth 2, a "group")
      [group, group, ...]                 -> sum (XOR for Z2) of the groups' modes (depth 3)
      ('MODE', [expr, ...])               -> mode of sub-expressions
      ('SUM', [(coef, expr), ...])        -> linear combination of sub-expressions
    Mode: most frequent value; ties are broken by the value of the LAST sub-expression whose
    value is among the tied values.
    """
    if isinstance(x, Rec):
        return ('r', x)
    if isinstance(x, tuple) and len(x) == 2 and isinstance(x[0], str):
        tag, body = x
        if tag in ('MODE', 'MAJ'):
            return ('M', [norm_expr(e) for e in body])
        if tag in ('SUM', 'XOR'):
            out = []
            for e in body:
                if isinstance(e, tuple) and len(e) == 2 and isinstance(e[0], (int, np.integer)) \
                        and not isinstance(e[1], Rec):
                    out.append((int(e[0]), norm_expr(e[1])))
                elif _is_term(e):
                    out.append((int(e[0]), ('r', e[1])))
                else:
                    out.append((1, norm_expr(e)))
            return ('L', out)
        raise IRError('unknown expression tag %r' % tag)
    if isinstance(x, (list, tuple)) and len(x) == 0:
        return ('L', [])                      # empty form: value 0
    if _is_form(x):
        return ('L', [(int(c), ('r', r)) for c, r in x])
    if isinstance(x, (list, tuple)) and len(x) > 0 and all(_is_form(f) for f in x):
        return ('M', [norm_expr(f) for f in x])
    if isinstance(x, (list, tuple)) and len(x) > 0 and all(
            isinstance(g, (list, tuple)) and len(g) > 0 and all(_is_form(f) for f in g) for g in x):
        return ('L', [(1, ('M', [norm_expr(f) for f in g])) for g in x])
    raise IRError('cannot interpret syndrome expression %r' % (x,))


def expr_recs(e, out=None):
    if out is None:
        out = []
    if e[0] == 'r':
        out.append(e[1])
    elif e[0] == 'L':
        for c, s in e[1]:
            expr_recs(s, out)
    else:
        for s in e[1]:
            expr_recs(s, out)
    return out


def expr_text(e):
    if e[0] == 'r':
        return 'r%d' % e[1].index
    if e[0] == 'L':
        return 'L%d ' % len(e[1]) + ' '.join('%d %s' % (c, expr_text(s)) for c, s in e[1])
    return 'M%d ' % len(e[1]) + ' '.join(expr_text(s) for s in e[1])


def expr_eval(e, recvals, mod):
    """Reference evaluation (used by tests and by the Python reader)."""
    if e[0] == 'r':
        return int(recvals[e[1]]) % mod
    if e[0] == 'L':
        return sum(c * expr_eval(s, recvals, mod) for c, s in e[1]) % mod
    vals = [expr_eval(s, recvals, mod) for s in e[1]]
    cnt = [vals.count(v) for v in range(mod)]
    best = max(cnt)
    tied = [v for v in range(mod) if cnt[v] == best]
    if len(tied) == 1:
        return tied[0]
    for v in reversed(vals):
        if v in tied:
            return v
    return tied[0]


# ----------------------------------------------------------------------------------------------
class _OpContainer:
    """Shared op-adding logic of Circuit and OfflineBlock."""

    def _add_op(self, ticks, tick, name, targets, link, noiseless, owner):
        c = self._root()
        if not isinstance(tick, (int, np.integer)) or tick < 0:
            raise IRError('tick must be a non-negative int, got %r' % (tick,))
        tick = int(tick)
        name = name.upper()
        if name not in ALL_OPS:
            raise IRError('unknown op %r' % name)
        if name in CLASSICAL:
            if owner != 'main':
                raise IRError('classical control is not allowed inside offline blocks')
            pairs = _pairs_rec_q(targets)
            for rec, q in pairs:
                if rec.kind != 'Q':
                    raise IRError('%s needs qubit records' % name)
                c._check_qubit(q)
            c._before[tick].append(('CQ', name, pairs))
            return None
        tg = self._norm_targets(name, targets)
        if len(tg) == 0:
            return [] if (name in QMEAS or name in TMEAS) else None
        for m, a in Op(name, tg).qudits():
            if m == 'Q':
                c._check_qubit(a)
            else:
                c._check_qutrit(a)
        if link is not None:
            link = c._norm_link(name, tg, link)
            if owner != 'main':
                raise IRError('links are not allowed inside offline blocks')
        if name == 'CC' and owner != 'main':
            raise IRError('CC is not allowed inside offline blocks')
        recs = None
        if name in QMEAS or name in TMEAS:
            kind = 'Q' if name in QMEAS else 'T'
            recs = []
            for a in tg:
                r = Rec(len(c._recs), kind, a, name, owner)
                c._recs.append(r)
                recs.append(r)
        c._seq += 1
        op = Op(name, tg, link, noiseless, recs, c._seq)
        ticks[tick].append(op)
        return list(recs) if recs is not None else None

    @staticmethod
    def _norm_targets(name, targets):
        k = arity(name)
        tl = list(targets)
        if k == 1:
            out = []
            for a in tl:
                if not isinstance(a, (int, np.integer)):
                    raise IRError('%s targets must be ints, got %r' % (name, a))
                out.append(int(a))
            return tuple(out)
        if len(tl) and isinstance(tl[0], (tuple, list)):
            out = []
            for tup in tl:
                if len(tup) != k:
                    raise IRError('%s needs %d-tuples, got %r' % (name, k, tup))
                out.append(tuple(int(a) for a in tup))
            return tuple(out)
        if len(tl) % k:
            raise IRError('%s needs a multiple of %d targets' % (name, k))
        return tuple(tuple(int(a) for a in tl[i:i + k]) for i in range(0, len(tl), k))


def _pairs_rec_q(targets):
    tl = list(targets)
    if len(tl) and isinstance(tl[0], (tuple, list)):
        pairs = [(a, b) for a, b in tl]
    else:
        if len(tl) % 2:
            raise IRError('classical control needs (rec, qubit) pairs')
        pairs = list(zip(tl[0::2], tl[1::2]))
    for rec, q in pairs:
        if not isinstance(rec, Rec):
            raise IRError('classical control: first element of each pair must be a Rec')
    return [(rec, int(q)) for rec, q in pairs]


class OfflineBlock(_OpContainer):
    """A verified-ancilla factory (spec 4.7). Created by Circuit.offline_block(tick, max_attempts).

    blk.op(local_tick, name, targets, noiseless=False) adds ops on the block's own local clock
    (ticks 0, 1, 2, ...), blk.accept([(coef, rec), ...], kind='T'|'Q') adds an acceptance
    condition (a linear form of block records that must be 0). The block executes before the ops
    of its main tick; its qudits whose last block op is not a measurement are allocated on the
    main clock at that tick.
    """

    def __init__(self, circ, tick, max_attempts, name, bid):
        self.circ = circ
        self.tick = int(tick)
        self.max_attempts = int(max_attempts)
        self.name = name
        self.bid = bid
        self.ticks = defaultdict(list)
        self.conds = []

    def _root(self):
        return self.circ

    def op(self, tick, name, targets, link=None, noiseless=False):
        return self._add_op(self.ticks, tick, name, targets, link, noiseless, self)

    def accept(self, terms, kind='T'):
        kind = kind.upper()
        if kind not in ('T', 'Q'):
            raise IRError('accept kind must be T or Q')
        tl = []
        for coef, rec in terms:
            if not isinstance(rec, Rec):
                raise IRError('accept terms must be (coef, Rec)')
            if rec.owner is not self:
                raise IRError('accept conditions may only use records of their own block')
            if rec.kind != kind:
                raise IRError('accept kind %s does not match record kind %s' % (kind, rec.kind))
            m = 3 if kind == 'T' else 2
            if int(coef) % m:
                tl.append((int(coef) % m, rec))
        self.conds.append((kind, tl))

    def qudits(self):
        s = set()
        for ops in self.ticks.values():
            for op in ops:
                s.update(op.qudits())
        return s


# ----------------------------------------------------------------------------------------------
class Circuit(_OpContainer):
    def __init__(self):
        self.nq = 0
        self.nt = 0
        self.qnames = []
        self.tnames = []
        self._ticks = defaultdict(list)       # tick -> [Op]
        self._before = defaultdict(list)      # tick -> classical control (executed before the ops)
        self._after = defaultdict(list)       # tick -> RTDEC / CATLOGICAL (executed after the ops)
        self._blocks = defaultdict(list)      # tick -> [OfflineBlock]
        self._allocs = defaultdict(list)      # tick -> [(module, id)]
        self._noiseless_ticks = set()
        self._recs = []
        self._dets = []
        self._seq = 0
        self._nblocks = 0
        self._ndec = 0
        self.catalyst = None
        self.w = 0
        self.branchq = {}
        self.outer = None
        self.meta = {}
        self.last_write = None

    def _root(self):
        return self

    # ------------------------------------------------------------------ allocation
    def qubit(self, name=None):
        self.qnames.append(name if name is not None else 'q%d' % self.nq)
        self.nq += 1
        return self.nq - 1

    def qutrit(self, name=None):
        self.tnames.append(name if name is not None else 't%d' % self.nt)
        self.nt += 1
        return self.nt - 1

    def qubits(self, n, prefix='q'):
        return [self.qubit('%s%d' % (prefix, i)) for i in range(n)]

    def qutrits(self, n, prefix='t'):
        return [self.qutrit('%s%d' % (prefix, i)) for i in range(n)]

    def _check_qubit(self, q):
        if not (0 <= q < self.nq):
            raise IRError('qubit %r out of range (have %d)' % (q, self.nq))

    def _check_qutrit(self, t):
        if not (0 <= t < self.nt):
            raise IRError('qutrit %r out of range (have %d)' % (t, self.nt))

    # ------------------------------------------------------------------ declarations
    def set_catalyst(self, code, data_ids, init='plus'):
        """code: dict in the codes.json schema (name, n, HX, HZ, xL, zL) or a code name found by
        load_code. data_ids: the n2 catalyst data qutrits in code order. init: 'plus' or 'omega'."""
        if isinstance(code, str):
            code = load_code(code)
        code = dict(code)
        n = int(code.get('n', len(code['xL'])))
        data_ids = [int(t) for t in data_ids]
        if len(data_ids) != n or len(set(data_ids)) != n:
            raise IRError('catalyst needs %d distinct data qutrits' % n)
        for t in data_ids:
            self._check_qutrit(t)
        if init not in ('plus', 'omega'):
            raise IRError("init must be 'plus' or 'omega'")
        HX = np.array(code['HX'], dtype=np.int64).reshape(-1, n) % 3
        HZ = np.array(code['HZ'], dtype=np.int64).reshape(-1, n) % 3
        xL = np.array(code['xL'], dtype=np.int64) % 3
        zL = np.array(code['zL'], dtype=np.int64) % 3
        if (HX @ HZ.T % 3).any():
            raise IRError('catalyst: HX HZ^T != 0')
        if (HZ @ xL % 3).any() or (HX @ zL % 3).any():
            raise IRError('catalyst: logicals do not commute with the checks')
        if int(xL @ zL) % 3 != 1:
            raise IRError('catalyst: xL.zL must be 1 mod 3')
        if gf3.rank(HX) + gf3.rank(HZ) != n - 1:
            raise IRError('catalyst: k != 1')
        code['n'] = n
        code.setdefault('name', 'catalyst')
        self.catalyst = dict(code=code, data=data_ids, init=init, HX=HX, HZ=HZ, xL=xL, zL=zL)

    def set_branches(self, w):
        if not (1 <= int(w) <= 16):
            raise IRError('need 1 <= w <= 16 branch bits')
        self.w = int(w)

    def branch_qubit(self, r, q):
        if not (0 <= r < self.w):
            raise IRError('branch bit %d out of range' % r)
        self._check_qubit(q)
        self.branchq[int(r)] = int(q)

    def set_outer(self, outer):
        """Outer-code data for post-processing (written to <pir>.outer.json). Recognized keys:
        data_ids (qubit ids of the outer data in the outer code's order, used for the per-shot frame
        output), xbar, zbar (qubit ids of the supports of Xbar and Zbar, used by the engine for the
        strict-policy fidelity)."""
        self.outer = dict(outer)

    def alloc(self, tick, qubits=(), qutrits=()):
        """Declare qudits as prepared-state allocations at `tick` (live from that tick, no reset)."""
        for q in qubits:
            self._check_qubit(q)
            self._allocs[int(tick)].append(('Q', int(q)))
        for t in qutrits:
            self._check_qutrit(t)
            self._allocs[int(tick)].append(('T', int(t)))

    def noiseless_tick(self, tick):
        self._noiseless_ticks.add(int(tick))

    # ------------------------------------------------------------------ ops
    def op(self, tick, name, targets, link=None, noiseless=False):
        return self._add_op(self._ticks, tick, name, targets, link, noiseless, 'main')

    def _norm_link(self, name, tg, link):
        if not isinstance(link, (tuple, list)) or not link:
            raise IRError('bad link %r' % (link,))
        kind = str(link[0]).upper()
        if kind == 'CAT':
            if len(link) != 4:
                raise IRError("CAT link is ('CAT', group, 'Z'|'X', {pos: coef})")
            _, grp, typ, h = link
            typ = str(typ).upper()
            if name not in ('TM', 'TMX') or len(tg) != 1:
                raise IRError('CAT link needs a single-target TM or TMX')
            if (typ == 'Z') != (name == 'TM'):
                raise IRError('CAT link: type Z goes with TM, type X with TMX')
            grp = str(grp)
            if not grp or any(ch.isspace() for ch in grp):
                raise IRError('CAT group id must be a non-empty token')
            hd = {int(k): int(v) % 3 for k, v in dict(h).items() if int(v) % 3}
            return ('CAT', grp, typ, hd)
        if kind == 'CATBLOCK':
            if len(link) != 2:
                raise IRError("CATBLOCK link is ('CATBLOCK', 'Z'|'X')")
            typ = str(link[1]).upper()
            if (typ == 'Z') != (name == 'TM') or name not in ('TM', 'TMX'):
                raise IRError('CATBLOCK Z goes with TM, X with TMX')
            return ('CATBLOCK', typ)
        if kind == 'OUTX':
            if name not in ('M', 'MX') or len(tg) != 1:
                raise IRError('OUTX link needs a single-target M or MX')
            mask = link[1]
            if isinstance(mask, (int, np.integer)):
                bits = [(int(mask) >> r) & 1 for r in range(self.w)]
            else:
                bits = [int(b) & 1 for b in mask]
            return ('OUTX', tuple(bits))
        if kind == 'FINAL':
            if name != 'TMX':
                raise IRError('FINAL link needs TMX on all catalyst data')
            return ('FINAL',)
        raise IRError('unknown link kind %r' % kind)

    def catlogical(self, tick, kind, power=1):
        kind = kind.upper()
        if kind not in ('XL', 'ZL', 'CL'):
            raise IRError('catlogical kind must be XL, ZL or CL')
        self._after[int(tick)].append(('CATLOGICAL', kind, int(power)))

    def detector(self, terms, kind='Q', tags=()):
        kind = kind.upper()
        if kind not in ('Q', 'T'):
            raise IRError("detector kind must be 'Q' or 'T'")
        if isinstance(tags, str):
            tags = (tags,)
        for tg in tags:
            if not tg or any(ch in tg for ch in ', \t'):
                raise IRError('bad detector tag %r' % tg)
        m = 3 if kind == 'T' else 2
        tl = []
        for coef, rec in terms:
            if not isinstance(rec, Rec):
                raise IRError('detector terms must be (coef, Rec)')
            if rec.kind != kind:
                raise IRError('detector kind %s does not match record kind %s' % (kind, rec.kind))
            if int(coef) % m:
                tl.append((int(coef) % m, rec))
        did = len(self._dets)
        self._dets.append(dict(id=did, terms=tl, kind=kind, tags=tuple(tags)))
        return did

    def rtdec(self, tick, kind, **args):
        """Real-time decoder, executed after the ops of `tick` (spec 4.7).

        LUT3 / LUT2: table=<json path or dict>, targets=[qutrit or qubit ids],
                     syndrome=[digit, ...] (digit expressions as in norm_expr),
                     require_zero=[expr, ...] (optional: if any is nonzero, no correction is applied).
        REPMAJ:      blocks=[{'qubits': [q0..q_{n-1}], 'checks': [check_0, ..., check_{n-2}]}, ...],
                     mode='ref'|'maj'. check_k is a list of records (one per round, majority with
                     ties to the last round) or any digit expression; it is the parity of
                     Z_{q_k} Z_{q_{k+1}}.
        """
        kind = kind.upper()
        did = self._ndec
        self._ndec += 1
        if kind in ('LUT3', 'LUT2'):
            mod = 3 if kind == 'LUT3' else 2
            table = args.pop('table')
            targets = [int(a) for a in args.pop('targets')]
            syn = [norm_expr(d) for d in args.pop('syndrome')]
            req = [norm_expr(d) for d in args.pop('require_zero', [])]
            if args:
                raise IRError('unknown rtdec args %s' % list(args))
            for a in targets:
                (self._check_qutrit if mod == 3 else self._check_qubit)(a)
            for e in syn + req:
                for r in expr_recs(e):
                    if r.kind != ('T' if mod == 3 else 'Q'):
                        raise IRError('%s syndrome uses a record of the wrong kind' % kind)
            dec = dict(kind=kind, id=did, table=table, targets=targets, syn=syn, req=req)
        elif kind == 'REPMAJ':
            mode = args.pop('mode', 'ref')
            if mode not in ('ref', 'maj'):
                raise IRError("REPMAJ mode must be 'ref' or 'maj'")
            blocks = []
            for b in args.pop('blocks'):
                qs = [int(a) for a in b['qubits']]
                for a in qs:
                    self._check_qubit(a)
                checks = []
                for ch in b['checks']:
                    if isinstance(ch, (list, tuple)) and len(ch) and all(isinstance(r, Rec) for r in ch):
                        e = ('M', [('r', r) for r in ch])
                    else:
                        e = norm_expr(ch)
                    for r in expr_recs(e):
                        if r.kind != 'Q':
                            raise IRError('REPMAJ checks need qubit records')
                    checks.append(e)
                if len(checks) != len(qs) - 1:
                    raise IRError('REPMAJ block with %d qubits needs %d checks' % (len(qs), len(qs) - 1))
                blocks.append(dict(qubits=qs, checks=checks))
            if args:
                raise IRError('unknown rtdec args %s' % list(args))
            dec = dict(kind=kind, id=did, mode=mode, blocks=blocks)
        else:
            raise IRError('unknown rtdec kind %r' % kind)
        self._after[int(tick)].append(('RTDEC', dec))
        return did

    def offline_block(self, tick, max_attempts=50, name=None):
        blk = OfflineBlock(self, tick, max_attempts, name, self._nblocks)
        self._nblocks += 1
        self._blocks[int(tick)].append(blk)
        return blk

    # ------------------------------------------------------------------ write
    def write(self, path, noise=None):
        """Validate, compile (SI1000), add noise and write `path` plus sidecars
        (<stem>.catalyst.json, <stem>.outer.json, <stem>.lut<k>.json for dict tables,
        <stem>.meta.json). Returns the meta dict."""
        if noise is None:
            noise = NoiseModel('NONE')
        w = _Writer(self, noise, path)
        text, meta = w.run()
        with open(path, 'w') as f:
            f.write(text)
        with open(_stem(path) + '.meta.json', 'w') as f:
            json.dump(meta, f)
        self.last_write = meta
        return meta

    def to_pir(self, noise=None, path='/tmp/protosim_tmp.pir'):
        """Return the PIR text without writing (sidecars are still written next to `path`)."""
        if noise is None:
            noise = NoiseModel('NONE')
        text, meta = _Writer(self, noise, path).run()
        return text

    # ------------------------------------------------------------------ helpers
    @property
    def records(self):
        return list(self._recs)

    @property
    def detectors(self):
        return list(self._dets)

    def last_tick(self):
        ts = set(self._ticks) | set(self._before) | set(self._after) | set(self._blocks) | \
            set(self._allocs) | set(self._noiseless_ticks)
        return max(ts) if ts else -1


def _stem(path):
    return path[:-4] if path.endswith('.pir') else path


# ----------------------------------------------------------------------------------------------
_CODE_PATHS = [
    os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', 'codes'),
    '@QCAT_ROOT@/root/home/claude/work/thresh/codes/codes.json',
]


def load_code(name):
    """Find a code by name in thresh/codes/codes.json or protosim/codes/<name>.json."""
    cand = os.path.join(_CODE_PATHS[0], name + '.json')
    if os.path.exists(cand):
        d = json.load(open(cand))
        if isinstance(d, list):
            for e in d:
                if e.get('name') == name:
                    return e
            return d[0]
        return d
    for e in json.load(open(_CODE_PATHS[1])):
        if e['name'] == name:
            return e
    raise IRError('code %r not found' % name)


# ----------------------------------------------------------------------------------------------
class _SubTick:
    __slots__ = ('ops', 'orig', 'part', 'noiseless', 'index', 'was_empty', 'pre_items', 'barrier')

    def __init__(self, ops, orig, part, noiseless, was_empty=False):
        self.ops = ops
        self.orig = orig
        self.part = part              # 'pre', 'main', 'post'
        self.noiseless = noiseless
        self.index = None
        self.was_empty = was_empty
        self.pre_items = []           # ('BLOCK', blk), ('ALLOC', keys), ('CQ', ann): executed before the ops
        self.barrier = []             # extra qudits on which no H-H / TF-TFI cancellation may cross this sub-tick


def _compile_ops(ops, si1000):
    """Split one tick's ops into (pre, main, post) for SI1000; identity for SD6/NONE."""
    if not si1000:
        return [], list(ops), []
    pre, main, post = [], [], []
    for op in ops:
        n, nl = op.name, op.noiseless
        if n in ('CX', 'TSUM', 'TSUMI'):
            tg = tuple(t for (c, t) in op.targets)
            if n == 'CX':
                pre.append(Op('H', tg, None, nl)); main.append(Op('CZ', op.targets, None, nl))
                post.append(Op('H', tg, None, nl))
            else:
                pre.append(Op('TF', tg, None, nl))
                main.append(Op('TCZ' if n == 'TSUM' else 'TCZI', op.targets, None, nl))
                post.append(Op('TFI', tg, None, nl))
        elif n == 'RX':
            main.append(Op('R', op.targets, op.link, nl, op.recs)); post.append(Op('H', op.targets, None, nl))
        elif n == 'TRX':
            main.append(Op('TR', op.targets, op.link, nl, op.recs)); post.append(Op('TF', op.targets, None, nl))
        elif n == 'MX':
            pre.append(Op('H', op.targets, None, nl)); main.append(Op('M', op.targets, op.link, nl, op.recs))
        elif n == 'TMX':
            pre.append(Op('TFI', op.targets, None, nl)); main.append(Op('TM', op.targets, op.link, nl, op.recs))
        else:
            main.append(op)
    return pre, main, post


def ann_touch_pre(st):
    out = []
    for item in st.pre_items:
        if item[0] == 'CQ':
            out += [('Q', q) for rec, q in item[1][2]]
    return out


def _cancel(seq_items, ann_touch):
    """H-H and TF-TFI cancellation over a list of items in time order.

    seq_items: list of _SubTick or ('ANN', touched_qudits) markers. Mutates sub-tick op lists.
    A one-qudit H/TF/TFI op is split per target for the purpose of cancellation."""
    # explode multi-target 1q cancellable ops into single-target ops so they can cancel per qudit
    for it in seq_items:
        if isinstance(it, _SubTick):
            new = []
            for op in it.ops:
                if op.name in ('H', 'TF', 'TFI') and len(op.targets) > 1:
                    for a in op.targets:
                        new.append(Op(op.name, (a,), None, op.noiseless))
                else:
                    new.append(op)
            it.ops = new
    stack = defaultdict(list)    # qudit -> list of (subtick, op) or None (blocker)
    removed = set()
    for it in seq_items:
        if isinstance(it, _SubTick):
            for key in ann_touch_pre(it):
                stack[key].append(None)
            for key in it.barrier:
                stack[key].append(None)
            for op in it.ops:
                qs = op.qudits()
                if op.name in ('H', 'TF', 'TFI'):
                    key = qs[0]
                    st = stack[key]
                    if st and st[-1] is not None and (st[-1][1].name, op.name) in CANCEL_PAIRS:
                        prev = st.pop()
                        removed.add(id(prev[1]))
                        removed.add(id(op))
                        continue
                    st.append((it, op))
                else:
                    for key in qs:
                        stack[key].append(None)
        else:
            for key in it[1]:
                stack[key].append(None)
    for it in seq_items:
        if isinstance(it, _SubTick):
            it.ops = [op for op in it.ops if id(op) not in removed]
    return len(removed)


ONEQ = set(Q1) | set(T1)


def _merge_pure_1q(items):
    """Merge consecutive sub-ticks that hold only one-qudit gates on disjoint qudits (no annotation or
    pre-item in between, same noiseless flag). Returns the new item list and the number of merges."""
    out = []
    nmerge = 0
    for it in items:
        if isinstance(it, _SubTick) and out and isinstance(out[-1], _SubTick):
            prev = out[-1]
            pure = lambda st: st.ops and all(op.name in ONEQ for op in st.ops)  # noqa: E731
            if pure(prev) and pure(it) and not it.pre_items and prev.noiseless == it.noiseless:
                qa = set(k for op in prev.ops for k in op.qudits())
                qb = set(k for op in it.ops for k in op.qudits())
                if not (qa & qb):
                    prev.ops = prev.ops + it.ops
                    prev.part = prev.part + '+' + it.part
                    nmerge += 1
                    continue
        out.append(it)
    return out, nmerge


def _merge_1q(ops):
    """Re-merge consecutive single-target 1q ops of the same name/flag into one op (cosmetic)."""
    out = []
    for op in ops:
        if out and arity(op.name) == 1 and op.name in ('H', 'TF', 'TFI') and out[-1].name == op.name and \
                out[-1].noiseless == op.noiseless and out[-1].recs is None and op.link is None:
            out[-1] = Op(op.name, out[-1].targets + op.targets, None, op.noiseless)
        else:
            out.append(op)
    return out


class _Writer:
    def __init__(self, circ, noise, path):
        self.c = circ
        self.nm = noise
        self.path = path
        self.dir = os.path.dirname(os.path.abspath(path))
        self.stem = os.path.basename(_stem(path))

    # -------------------------------------------------------------- validation
    def validate(self):
        c = self.c
        errs = []
        last = c.last_tick()
        for t in range(last + 1):
            self._check_disjoint(c._ticks.get(t, []), 'tick %d' % t, errs)
        for blks in c._blocks.values():
            for b in blks:
                for t, ops in b.ticks.items():
                    self._check_disjoint(ops, 'block %d tick %d' % (b.bid, t), errs)
                for op_list in b.ticks.values():
                    for op in op_list:
                        if op.name in CLASSICAL or op.name == 'CC' or op.link is not None:
                            errs.append('block %d: illegal op %s' % (b.bid, op.name))
        # catalyst checks
        cat = c.catalyst
        catset = set(cat['data']) if cat else set()
        if cat is None:
            for t, ops in c._ticks.items():
                for op in ops:
                    if op.name == 'CC' or (op.link and op.link[0] in ('CAT', 'CATBLOCK', 'FINAL')):
                        errs.append('tick %d: %s needs set_catalyst' % (t, op.name))
            for t, anns in c._after.items():
                for a in anns:
                    if a[0] == 'CATLOGICAL':
                        errs.append('tick %d: CATLOGICAL needs set_catalyst' % t)
        else:
            HX, HZ, n = cat['HX'], cat['HZ'], cat['code']['n']
            for t, ops in c._ticks.items():
                for op in ops:
                    if op.link is None:
                        continue
                    k = op.link[0]
                    if k == 'CAT':
                        h = np.zeros(n, dtype=np.int64)
                        for pos, coef in op.link[3].items():
                            if not (0 <= pos < n):
                                errs.append('tick %d: CAT link position %d out of range' % (t, pos))
                            else:
                                h[pos] = coef
                        H = HZ if op.link[2] == 'Z' else HX
                        if not h.any() or not gf3.in_rowspace(H, h):
                            errs.append('tick %d: CAT link %s check %s not in the row space of H_%s' %
                                        (t, op.link[1], h.tolist(), op.link[2]))
                    elif k == 'CATBLOCK':
                        if len(op.targets) != n:
                            errs.append('tick %d: CATBLOCK needs %d targets' % (t, n))
                    elif k == 'FINAL':
                        if list(op.targets) != list(cat['data']):
                            errs.append('tick %d: FINAL must measure the catalyst data in code order' % t)
            # CC targets must be catalyst data, layers complete
            self._check_layers(errs)
        # branches
        if c.w:
            for r in range(c.w):
                if r not in c.branchq:
                    errs.append('branch bit %d has no BRANCHQ qubit' % r)
        for t, ops in c._ticks.items():
            for op in ops:
                if op.name == 'CC':
                    for (r, q, tt) in op.targets:
                        if not (0 <= r < c.w):
                            errs.append('tick %d: CC branch bit %d out of range (w=%d)' % (t, r, c.w))
                if op.link and op.link[0] == 'OUTX' and len(op.link[1]) != c.w:
                    errs.append('tick %d: OUTX mask needs %d bits' % (t, c.w))
        # record timing
        rec_tick = {}
        for t, ops in c._ticks.items():
            for op in ops:
                if op.recs:
                    for r in op.recs:
                        rec_tick[r.uid] = (t, 1)
        for t, blks in c._blocks.items():
            for b in blks:
                for ops in b.ticks.values():
                    for op in ops:
                        if op.recs:
                            for r in op.recs:
                                rec_tick[r.uid] = (t, 0)
        for t, anns in c._before.items():
            for a in anns:
                for rec, q in a[2]:
                    # executed before the ops of tick t (after its offline blocks)
                    if rec.uid not in rec_tick or not (rec_tick[rec.uid] < (t, 1)):
                        errs.append('tick %d: %s uses a record not measured before this tick' % (t, a[1]))
        for t, anns in c._after.items():
            for a in anns:
                if a[0] == 'RTDEC':
                    for r in self._dec_recs(a[1]):
                        if r.uid not in rec_tick or rec_tick[r.uid][0] > t:
                            errs.append('tick %d: RTDEC %d uses a record measured later' % (t, a[1]['id']))
        for d in c._dets:
            for coef, r in d['terms']:
                if r.uid not in rec_tick:
                    errs.append('detector %d uses an unmeasured record' % d['id'])
        if errs:
            raise IRError('IR validation failed:\n  ' + '\n  '.join(errs[:50]) +
                          ('\n  ... (%d more)' % (len(errs) - 50) if len(errs) > 50 else ''))

    @staticmethod
    def _dec_recs(dec):
        out = []
        if dec['kind'] in ('LUT3', 'LUT2'):
            for e in dec['syn'] + dec.get('req', []):
                expr_recs(e, out)
        else:
            for b in dec['blocks']:
                for e in b['checks']:
                    expr_recs(e, out)
        return out

    @staticmethod
    def _check_disjoint(ops, where, errs):
        seen = set()
        for op in ops:
            for key in op.qudits():
                if key in seen:
                    errs.append('%s: %s%d acted on twice' % (where, 'qubit ' if key[0] == 'Q' else 'qutrit ', key[1]))
                seen.add(key)

    def _check_layers(self, errs):
        c = self.c
        cat = c.catalyst
        data = set(cat['data'])
        # main session: several layers may be open at once (pipelined layers), as in the engine: a layer opens at the
        # first CC with its branch bit, every catalyst qutrit must meet the open layers in their opening order, and
        # the oldest layer closes as soon as it has targeted every catalyst qutrit
        opened = []   # list of [r, set of targets, start tick], oldest first

        def close():
            for cur in opened:
                if cur[1] != data:
                    errs.append('CC layer (bit %d, from tick %d) targets %d of %d catalyst qutrits' %
                                (cur[0], cur[2], len(cur[1]), len(data)))
            opened.clear()

        for t in range(c.last_tick() + 1):
            for blk in c._blocks.get(t, []):
                if blk.qudits() & {('T', d) for d in data}:
                    close()
            for op in c._ticks.get(t, []):
                if op.name == 'CC':
                    for (r, q, tt) in op.targets:
                        if tt not in data:
                            errs.append('tick %d: CC target %d is not catalyst data' % (t, tt))
                            continue
                        li = next((i for i, cur in enumerate(opened) if cur[0] == r), None)
                        if li is not None and tt in opened[li][1]:
                            close()
                            li = None
                        if li is None:
                            opened.append([r, set(), t])
                            li = len(opened) - 1
                        for i in range(li):
                            if tt not in opened[i][1]:
                                errs.append('tick %d: CC on catalyst qutrit %d reaches layer bit %d before the older '
                                            'open layer bit %d' % (t, tt, r, opened[i][0]))
                        opened[li][1].add(tt)
                        while opened and opened[0][1] == data:
                            opened.pop(0)
                elif op.link is not None and op.link[0] in ('CAT', 'CATBLOCK', 'FINAL', 'OUTX'):
                    close()
                elif op.name in TPAULI + ('TC',) and any(a in data for a in op.targets):
                    close()
            for a in c._after.get(t, []):
                if a[0] == 'CATLOGICAL':
                    close()
        close()

    # -------------------------------------------------------------- compile
    def build_sequence(self, ticks_dict, before, after, blocks, allocs, nl_ticks, last, is_block):
        """Return the time-ordered item list for one clock: _SubTick objects (with pre_items holding
        offline blocks, allocations and classical control executed before their ops) and
        ('AFTER', ann, tick) markers (RTDEC, CATLOGICAL) executed after the ops of their tick."""
        si = self.nm.si1000
        items = []
        for t in range(last + 1):
            ops = ticks_dict.get(t, [])
            pre, main, post = _compile_ops(ops, si)
            nl_flag = (t in nl_ticks) or (len(ops) > 0 and all(op.noiseless for op in ops))
            subs = []
            if not ops:
                subs.append(_SubTick([], t, 'main', nl_flag, was_empty=True))
            else:
                for part, pl in (('pre', pre), ('main', main), ('post', post)):
                    if pl:
                        subs.append(_SubTick(pl, t, part, nl_flag))
            if not is_block:
                pi = subs[0].pre_items
                for blk in blocks.get(t, []):
                    pi.append(('BLOCK', blk))
                if allocs.get(t):
                    pi.append(('ALLOC', list(allocs[t])))
                for a in before.get(t, []):
                    pi.append(('CQ', a))
            items += subs
            if not is_block:
                for a in after.get(t, []):
                    items.append(('AFTER', a, t))
        return items

    def ann_touch(self, item):
        """Qudits touched by an AFTER annotation (they block H-H / F-FINV cancellation)."""
        c = self.c
        a = item[1]
        if a[0] == 'CATLOGICAL':
            return [('T', d) for d in c.catalyst['data']]
        dec = a[1]
        if dec['kind'] == 'LUT3':
            return [('T', x) for x in dec['targets']]
        if dec['kind'] == 'LUT2':
            return [('Q', x) for x in dec['targets']]
        return [('Q', x) for b in dec['blocks'] for x in b['qubits']]

    @staticmethod
    def drop_empty(items):
        """Delete sub-ticks emptied by cancellation; their pre_items move to the next sub-tick."""
        out = []
        carry = []
        for it in items:
            if isinstance(it, _SubTick):
                if not it.ops and not it.was_empty:
                    carry += it.pre_items
                    continue
                if carry:
                    it.pre_items = carry + it.pre_items
                    carry = []
            out.append(it)
        if carry:
            st = _SubTick([], out[-1].orig if out and isinstance(out[-1], _SubTick) else 0, 'main', False,
                          was_empty=True)
            st.pre_items = carry
            out.append(st)
        return out

    # -------------------------------------------------------------- liveness
    @staticmethod
    def liveness(subticks, alloc_points):
        """subticks: list of _SubTick (with .index set 0..S-1). alloc_points: dict (mod,id) -> list of
        sub-tick indices where the qudit is allocated. Returns dict (mod,id) -> list of [a, b] live
        intervals (inclusive)."""
        ev = defaultdict(list)   # key -> list of (index, kind) kind in 'op','reset','meas','alloc'
        for st in subticks:
            for op in st.ops:
                k = 'meas' if (op.name in QMEAS or op.name in TMEAS) else \
                    ('reset' if (op.name in QRESET or op.name in TRESET) else 'op')
                for key in op.qudits():
                    ev[key].append((st.index, k))
        for key, idxs in alloc_points.items():
            for i in idxs:
                ev[key].append((i, 'alloc'))
        out = {}
        for key, lst in ev.items():
            lst.sort(key=lambda e: (e[0], 0 if e[1] == 'alloc' else 1))
            intervals = []
            start = lst[0][0]
            prev_i, prev_k = lst[0]
            for (i, k) in lst[1:]:
                if prev_k == 'meas' and k in ('reset', 'alloc') and i > prev_i:
                    intervals.append([start, prev_i])
                    start = i
                prev_i, prev_k = i, k
            intervals.append([start, prev_i])
            out[key] = intervals
        return out

    # -------------------------------------------------------------- noise
    def gate_noise(self, op):
        """Return (before, after) lists of (noise op, rate, flat targets)."""
        nm, p = self.nm, self.nm.p
        if nm.name == 'NONE' or op.noiseless:
            return [], []
        n = op.name
        si = nm.si1000
        g1 = p / 10 if si else p
        bef, aft = [], []
        flat = op.flat()
        if n in ('CX', 'CZ'):
            aft.append(('QDEP2', p, flat))
        elif n in T2:
            aft.append(('TDEP2', p, flat))
        elif n == 'CC':
            aft.append(('HDEP2', p, [a for (r, q, t) in op.targets for a in (q, t)]))
        elif n in Q1:
            aft.append(('QDEP1', g1, flat))
        elif n in T1:
            aft.append(('TDEP1', g1, flat))
        elif n == 'R':
            aft.append(('QXERR', 2 * p if si else p, flat))
        elif n == 'RX':
            aft.append(('QZERR', p, flat))
        elif n == 'M':
            bef.append(('QXERR', 5 * p if si else p, flat))
        elif n == 'MX':
            bef.append(('QZERR', p, flat))
        elif n == 'TR':
            aft.append(('TXERR', 2 * p if si else p, flat))
        elif n == 'TRX':
            aft.append(('TZERR', p, flat))
        elif n == 'TM':
            bef.append(('TXERR', 5 * p if si else p, flat))
        elif n == 'TMX':
            bef.append(('TZERR', p, flat))
        return bef, aft

    # -------------------------------------------------------------- main
    def run(self):
        c = self.c
        self.validate()
        nm = self.nm
        # record numbering (independent of the noise model): per main tick, blocks first, then ops
        idx = 0
        for t in range(c.last_tick() + 1):
            for blk in c._blocks.get(t, []):
                for bt in range(max(blk.ticks) + 1 if blk.ticks else 0):
                    for op in blk.ticks.get(bt, []):
                        if op.recs:
                            for r in op.recs:
                                r.index = idx
                                idx += 1
            for op in c._ticks.get(t, []):
                if op.recs:
                    for r in op.recs:
                        r.index = idx
                        idx += 1
        nrec = idx
        assert nrec == len(c._recs), (nrec, len(c._recs))

        main_items = self.build_sequence(c._ticks, c._before, c._after, c._blocks, c._allocs,
                                         c._noiseless_ticks, c.last_tick(), False)
        ncancel = 0
        if nm.si1000:
            # The engine adds the coset Z^u of the final check (spec 4.3.7) to the BRANCHQ qubits in the Z basis,
            # so no cancelled H pair may leave a BRANCHQ qubit rotated at the final check (V, HROT).
            bq = [('Q', q) for q in c.branchq.values()]
            for it in main_items:
                if isinstance(it, _SubTick) and any(op.link is not None and op.link[0] == 'FINAL' for op in it.ops):
                    it.barrier = list(bq)
            ncancel = _cancel([it if isinstance(it, _SubTick) else ('ANN', self.ann_touch(it))
                               for it in main_items], None)
            main_items = self.drop_empty(main_items)
        nmerged = 0
        if nm.si1000 and nm.merge_1q:
            main_items, nmerged = _merge_pure_1q(main_items)
        subticks = [it for it in main_items if isinstance(it, _SubTick)]
        for i, st in enumerate(subticks):
            st.index = i
            st.ops = _merge_1q(st.ops)
        # allocation points: explicit allocs and block outputs at the sub-tick holding them
        alloc_points = defaultdict(list)
        for st in subticks:
            for item in st.pre_items:
                if item[0] == 'ALLOC':
                    for key in item[1]:
                        alloc_points[key].append(st.index)
                elif item[0] == 'BLOCK':
                    blk = item[1]
                    last_kind = {}
                    for bt in sorted(blk.ticks):
                        for op in blk.ticks[bt]:
                            k = 'meas' if (op.name in QMEAS or op.name in TMEAS) else 'other'
                            for key in op.qudits():
                                last_kind[key] = k
                    for key, k in last_kind.items():
                        if k != 'meas':
                            alloc_points[key].append(st.index)
        live = self.liveness(subticks, alloc_points)
        # live sets per sub-tick
        S = len(subticks)
        add = defaultdict(list)
        rem = defaultdict(list)
        for key, ivs in live.items():
            for a, b in ivs:
                if a < S:
                    add[a].append(key)
                    rem[min(b, S - 1) + 1].append(key)

        # detector placement: sub-tick containing the last record (block records -> the block's tick)
        rec_pos = {}
        for st in subticks:
            for op in st.ops:
                if op.recs:
                    for r in op.recs:
                        rec_pos[r.uid] = ('S', st.index)
        block_tick = {}
        for st in subticks:
            for item in st.pre_items:
                if item[0] == 'BLOCK':
                    block_tick[item[1].bid] = st.index
                    for ops in item[1].ticks.values():
                        for op in ops:
                            if op.recs:
                                for r in op.recs:
                                    rec_pos[r.uid] = ('B', item[1].bid)
        dets_at_sub = defaultdict(list)
        dets_after_block = defaultdict(list)
        det_tick = [None] * len(c._dets)
        for d in c._dets:
            poss = [rec_pos[r.uid] for _, r in d['terms']]
            subs = [p[1] for p in poss if p[0] == 'S']
            if subs:
                s = max(subs)
                dets_at_sub[s].append(d)
                det_tick[d['id']] = s
            elif poss:
                b = poss[-1][1]
                dets_after_block[b].append(d)
            else:
                # empty detector: place at sub-tick 0
                dets_at_sub[0].append(d)
                det_tick[d['id']] = 0
        for b, ds in dets_after_block.items():
            for d in ds:
                det_tick[d['id']] = block_tick.get(b, 0)

        # ---------------------------------------------------------------- emit
        out = []
        out.append('PIR 1')
        out.append('# noise %s p=%r resonator=%s merge_1q=%d' % (nm.name, nm.p, nm.resonator, int(nm.merge_1q)))
        out.append('QUBITS %d' % c.nq)
        out.append('QUTRITS %d' % c.nt)
        if c.catalyst is not None:
            cp = os.path.join(self.dir, self.stem + '.catalyst.json')
            code = {k: (v.tolist() if isinstance(v, np.ndarray) else v) for k, v in c.catalyst['code'].items()}
            with open(cp, 'w') as f:
                json.dump([code], f)
            out.append('CATALYST %s %s init=%s %s' % (os.path.basename(cp), code['name'], c.catalyst['init'],
                                                      ' '.join(str(t) for t in c.catalyst['data'])))
        if c.w:
            out.append('BRANCHES %d' % c.w)
            for r in range(c.w):
                out.append('BRANCHQ %d %d' % (r, c.branchq[r]))
        if c.outer is not None:
            op_ = os.path.join(self.dir, self.stem + '.outer.json')
            with open(op_, 'w') as f:
                json.dump(c.outer, f, default=_jsonable)
            out.append('OUTER %s' % os.path.basename(op_))
            if 'data_ids' in c.outer:
                out.append('OUTERDATA %s' % ' '.join(str(int(q)) for q in c.outer['data_ids']))
            if 'xbar' in c.outer:
                out.append('XBAR %s' % ' '.join(str(int(q)) for q in c.outer['xbar']))
            if 'zbar' in c.outer:
                out.append('ZBAR %s' % ' '.join(str(int(q)) for q in c.outer['zbar']))
        self.nloc = 0
        self.nlines = 0
        self.lut_files = {}
        rate_hist = defaultdict(int)
        live_counts = []
        live_now = set()
        tick_orig = []
        ndet_written = 0
        for it in main_items:
            if isinstance(it, _SubTick):
                st = it
                # an interval ending at b is removed at b+1 BEFORE a new interval starting at b+1 is added
                for key in rem.get(st.index, []):
                    live_now.discard(key)
                for key in add.get(st.index, []):
                    live_now.add(key)
                tick_orig.append(st.orig)
                live_counts.append([sum(1 for k in live_now if k[0] == 'Q'), sum(1 for k in live_now if k[0] == 'T')])
                out.append('TICK  # %d (orig %d %s)' % (st.index, st.orig, st.part))
                for item in st.pre_items:
                    if item[0] == 'BLOCK':
                        self._emit_block(out, item[1], rate_hist)
                        for d in dets_after_block.get(item[1].bid, []):
                            out.append(self._det_line(d))
                            ndet_written += 1
                    elif item[0] == 'CQ':
                        a = item[1]
                        out.append('%s %s' % (a[1], ' '.join('%d %d' % (rec.index, q) for rec, q in a[2])))
                self._emit_ops_and_noise(out, st, live_now, rate_hist)
                for d in dets_at_sub.get(st.index, []):
                    out.append(self._det_line(d))
                    ndet_written += 1
            else:
                a = it[1]
                if a[0] == 'CATLOGICAL':
                    out.append('CATLOGICAL %s %d' % (a[1], a[2]))
                else:
                    out.append(self._rtdec_line(a[1]))
        assert ndet_written == len(c._dets)
        text = '\n'.join(out) + '\n'
        meta = dict(
            meta=c.meta, noise=dict(name=nm.name, p=nm.p, resonator=nm.resonator, merge_1q=nm.merge_1q),
            nqubits=c.nq, nqutrits=c.nt, nrec=nrec, ndet=len(c._dets), ntick=S,
            nloc=self.nloc, nnoise_lines=self.nlines, ncancelled=ncancel, nmerged_1q=nmerged,
            tick_orig=tick_orig, live_counts=live_counts, det_tick=det_tick,
            det_tags=[list(d['tags']) for d in c._dets], det_kind=[d['kind'] for d in c._dets],
            rec_kind=[r.kind for r in sorted(c._recs, key=lambda r: r.index)],
            rec_qudit=[r.qudit for r in sorted(c._recs, key=lambda r: r.index)],
            rate_hist=sorted([[k[0], k[1], v] for k, v in rate_hist.items()]),
            qubit_names=c.qnames, qutrit_names=c.tnames,
            live_intervals={'%s%d' % k: v for k, v in sorted(live.items())},
            lut_files=self.lut_files,
            nblocks=c._nblocks,
        )
        return text, meta

    # -------------------------------------------------------------- emit helpers
    def _noise_line(self, out, kind, rate, targets, rate_hist):
        if not targets or rate <= 0:
            return
        out.append('%s %r %s' % (kind, float(rate), ' '.join(str(a) for a in targets)))
        nper = 2 if kind in ('QDEP2', 'TDEP2', 'HDEP2') else 1
        nl = len(targets) // nper
        self.nloc += nl
        self.nlines += 1
        rate_hist[(kind, float(rate))] += nl

    def _op_line(self, op):
        if op.name == 'CC':
            return 'CC ' + ' '.join('%d %d %d' % tr for tr in op.targets)
        return op.name + ' ' + ' '.join(str(a) for a in op.flat())

    def _link_line(self, link):
        k = link[0]
        if k == 'CAT':
            return 'QLINK_CAT %s %s %s' % (link[1], link[2], ' '.join('%d:%d' % (p, v) for p, v in sorted(link[3].items())))
        if k == 'CATBLOCK':
            return 'QLINK_CATBLOCK %s' % link[1]
        if k == 'OUTX':
            return 'QLINK_OUTX %s' % ' '.join(str(b) for b in link[1])
        return 'QLINK_FINAL'

    def _emit_ops_and_noise(self, out, st, live_now, rate_hist):
        nm = self.nm
        noisy_tick = (nm.name != 'NONE') and not st.noiseless
        befores, afters = [], []
        acted = set()
        has_rm = {'Q': False, 'T': False}
        for op in st.ops:
            for key in op.qudits():
                acted.add(key)
            if not op.noiseless and (op.name in QRESET + QMEAS or op.name in TRESET + TMEAS):
                has_rm[module_of(op.name)] = True
            if noisy_tick:
                b, a = self.gate_noise(op)
                befores += b
                afters += a
        for kind, rate, tg in befores:
            self._noise_line(out, kind, rate, tg, rate_hist)
        for op in st.ops:
            if op.link is not None:
                out.append(self._link_line(op.link))
            out.append(self._op_line(op))
        for kind, rate, tg in afters:
            self._noise_line(out, kind, rate, tg, rate_hist)
        if noisy_tick:
            idle = sorted(k for k in live_now if k not in acted)
            iq = [a for m, a in idle if m == 'Q']
            it_ = [a for m, a in idle if m == 'T']
            p = nm.p
            ir = p / 10 if nm.si1000 else p
            self._noise_line(out, 'QDEP1', ir, iq, rate_hist)
            self._noise_line(out, 'TDEP1', ir, it_, rate_hist)
            if nm.si1000:
                if nm.resonator == 'global':
                    rq = rt = has_rm['Q'] or has_rm['T']
                else:
                    rq, rt = has_rm['Q'], has_rm['T']
                if rq:
                    self._noise_line(out, 'QDEP1', 2 * p, iq, rate_hist)
                if rt:
                    self._noise_line(out, 'TDEP1', 2 * p, it_, rate_hist)

    def _emit_block(self, out, blk, rate_hist):
        c = self.c
        last = max(blk.ticks) if blk.ticks else -1
        items = self.build_sequence(blk.ticks, {}, {}, {}, {}, set(), last, True)
        if self.nm.si1000:
            _cancel(items, None)
            items = [it for it in items if not (not it.ops and not it.was_empty)]
            if self.nm.merge_1q:
                items, _ = _merge_pure_1q(items)
        for i, st in enumerate(items):
            st.index = i
            st.ops = _merge_1q(st.ops)
        live = self.liveness(items, {})
        S = len(items)
        # output qudits (last block op is not a measurement) stay live until the block's last tick
        last_kind = {}
        for st in items:
            for op in st.ops:
                k = 'meas' if (op.name in QMEAS or op.name in TMEAS) else 'other'
                for key in op.qudits():
                    last_kind[key] = k
        for key, k in last_kind.items():
            if k != 'meas' and key in live:
                live[key][-1][1] = S - 1
        add = defaultdict(list)
        rem = defaultdict(list)
        for key, ivs in live.items():
            for a, b in ivs:
                add[a].append(key)
                rem[b + 1].append(key)
        out.append('OFFLINE_BEGIN %d %d' % (blk.bid, blk.max_attempts))
        live_now = set()
        for st in items:
            for key in rem.get(st.index, []):
                live_now.discard(key)
            for key in add.get(st.index, []):
                live_now.add(key)
            out.append('TICK  # block %d local %d (orig %d %s)' % (blk.bid, st.index, st.orig, st.part))
            self._emit_ops_and_noise(out, st, live_now, rate_hist)
        conds = []
        for kind, terms in blk.conds:
            conds.append('%s %d %s' % (kind, len(terms), ' '.join('%d:%d' % (cf, r.index) for cf, r in terms)))
        out.append('OFFLINE_END %d %d %s' % (blk.bid, len(conds), ' '.join(conds)))

    def _det_line(self, d):
        tags = ','.join(d['tags']) if d['tags'] else '-'
        return 'DET %d %s %s %s' % (d['id'], tags, d['kind'],
                                    ' '.join('%d:%d' % (cf, r.index) for cf, r in d['terms']))

    def _table_path(self, table, mod):
        if isinstance(table, str):
            p = table
            if not os.path.isabs(p):
                p = os.path.abspath(p)
            return p
        key = id(table)
        if key not in self.lut_files:
            fn = '%s.lut%d.json' % (self.stem, len(self.lut_files))
            with open(os.path.join(self.dir, fn), 'w') as f:
                json.dump(table, f)
            self.lut_files[key] = fn
        return self.lut_files[key]

    def _rtdec_line(self, dec):
        k = dec['kind']
        if k in ('LUT3', 'LUT2'):
            path = self._table_path(dec['table'], 3 if k == 'LUT3' else 2)
            line = 'RTDEC %s %d TABLE %s TARGETS %d %s SYN %d %s' % (
                k, dec['id'], path, len(dec['targets']), ' '.join(str(a) for a in dec['targets']),
                len(dec['syn']), ' '.join(expr_text(e) for e in dec['syn']))
            if dec.get('req'):
                line += ' REQ %d %s' % (len(dec['req']), ' '.join(expr_text(e) for e in dec['req']))
            return line
        parts = ['RTDEC REPMAJ %d MODE %s NB %d' % (dec['id'], dec['mode'], len(dec['blocks']))]
        for b in dec['blocks']:
            parts.append('BLOCK %d %s %s' % (len(b['qubits']), ' '.join(str(a) for a in b['qubits']),
                                            ' '.join(expr_text(e) for e in b['checks'])))
        return ' '.join(parts)


def _jsonable(o):
    if isinstance(o, np.integer):
        return int(o)
    if isinstance(o, np.floating):
        return float(o)
    if isinstance(o, np.ndarray):
        return o.tolist()
    if isinstance(o, Rec):
        return o.index
    if isinstance(o, (set, tuple)):
        return list(o)
    raise TypeError(type(o))


# ----------------------------------------------------------------------------------------------
# PIR reader (Python), for tests, the validator and post-processing
def parse_expr(tokens, pos):
    tk = tokens[pos]
    if tk[0] == 'r':
        return ('r', int(tk[1:])), pos + 1
    n = int(tk[1:])
    pos += 1
    if tk[0] == 'L':
        terms = []
        for _ in range(n):
            coef = int(tokens[pos])
            e, pos = parse_expr(tokens, pos + 1)
            terms.append((coef, e))
        return ('L', terms), pos
    if tk[0] == 'M':
        items = []
        for _ in range(n):
            e, pos = parse_expr(tokens, pos)
            items.append(e)
        return ('M', items), pos
    raise IRError('bad expression token %r' % tk)


def eval_expr_idx(e, recvals, mod):
    """Evaluate a parsed expression whose leaves are record indices."""
    if e[0] == 'r':
        return int(recvals[e[1]]) % mod
    if e[0] == 'L':
        return sum(c * eval_expr_idx(s, recvals, mod) for c, s in e[1]) % mod
    vals = [eval_expr_idx(s, recvals, mod) for s in e[1]]
    cnt = [vals.count(v) for v in range(mod)]
    best = max(cnt)
    tied = [v for v in range(mod) if cnt[v] == best]
    if len(tied) == 1:
        return tied[0]
    for v in reversed(vals):
        if v in tied:
            return v
    return tied[0]


def read_pir(path):
    """Parse a PIR file into a dict: header fields and a flat instruction list.

    Instructions are dicts with key 'op' and fields; noise instructions carry 'loc0' (index of the
    first location of the line) and 'rate'. Main ticks are counted in 'tick' (block-internal ticks
    do not advance it)."""
    d = dict(qubits=0, qutrits=0, catalyst=None, branches=0, branchq={}, outer=None, outer_data=None,
             xbar=None, zbar=None, instrs=[], nrec=0, nloc=0, ntick=0)
    base = os.path.dirname(os.path.abspath(path))
    tick = -1
    in_block = None
    pending_link = None
    nrec = 0
    nloc = 0
    with open(path) as f:
        lines = f.readlines()
    for raw in lines:
        line = raw.split('#', 1)[0].strip()
        if not line:
            continue
        tok = line.split()
        h = tok[0]
        if h == 'PIR':
            continue
        if h == 'QUBITS':
            d['qubits'] = int(tok[1]); continue
        if h == 'QUTRITS':
            d['qutrits'] = int(tok[1]); continue
        if h == 'CATALYST':
            p = tok[1] if os.path.isabs(tok[1]) else os.path.join(base, tok[1])
            codes = json.load(open(p))
            code = next(e for e in codes if e['name'] == tok[2]) if isinstance(codes, list) else codes
            init = tok[3].split('=')[1]
            d['catalyst'] = dict(code=code, init=init, data=[int(x) for x in tok[4:]])
            continue
        if h == 'BRANCHES':
            d['branches'] = int(tok[1]); continue
        if h == 'BRANCHQ':
            d['branchq'][int(tok[1])] = int(tok[2]); continue
        if h == 'OUTER':
            d['outer'] = tok[1]; continue
        if h == 'OUTERDATA':
            d['outer_data'] = [int(x) for x in tok[1:]]; continue
        if h == 'XBAR':
            d['xbar'] = [int(x) for x in tok[1:]]; continue
        if h == 'ZBAR':
            d['zbar'] = [int(x) for x in tok[1:]]; continue
        if h == 'TICK':
            if in_block is None:
                tick += 1
            d['instrs'].append(dict(op='TICK', tick=tick, block=in_block))
            continue
        if h == 'OFFLINE_BEGIN':
            in_block = int(tok[1])
            d['instrs'].append(dict(op='OFFLINE_BEGIN', id=int(tok[1]), max_attempts=int(tok[2]), tick=tick))
            continue
        if h == 'OFFLINE_END':
            ncond = int(tok[2])
            pos = 3
            conds = []
            for _ in range(ncond):
                kind = tok[pos]; nt = int(tok[pos + 1]); pos += 2
                terms = [tuple(int(x) for x in tok[pos + i].split(':')) for i in range(nt)]
                pos += nt
                conds.append((kind, terms))
            d['instrs'].append(dict(op='OFFLINE_END', id=int(tok[1]), conds=conds, tick=tick))
            in_block = None
            continue
        if h.startswith('QLINK_'):
            k = h[6:]
            if k == 'CAT':
                pending_link = ('CAT', tok[1], tok[2], {int(a.split(':')[0]): int(a.split(':')[1]) for a in tok[3:]})
            elif k == 'CATBLOCK':
                pending_link = ('CATBLOCK', tok[1])
            elif k == 'OUTX':
                pending_link = ('OUTX', tuple(int(x) for x in tok[1:]))
            elif k == 'FINAL':
                pending_link = ('FINAL',)
            continue
        if h in NOISE_OPS:
            rate = float(tok[1])
            tg = [int(x) for x in tok[2:]]
            nper = 2 if h in ('QDEP2', 'TDEP2', 'HDEP2') else 1
            d['instrs'].append(dict(op=h, rate=rate, targets=tg, loc0=nloc, nloc=len(tg) // nper,
                                    tick=tick, block=in_block))
            nloc += len(tg) // nper
            continue
        if h == 'DET':
            terms = [tuple(int(x) for x in a.split(':')) for a in tok[4:]]
            d['instrs'].append(dict(op='DET', id=int(tok[1]), tags=[] if tok[2] == '-' else tok[2].split(','),
                                    kind=tok[3], terms=terms, tick=tick))
            continue
        if h in ('CQZ', 'CQX'):
            v = [int(x) for x in tok[1:]]
            d['instrs'].append(dict(op=h, pairs=list(zip(v[0::2], v[1::2])), tick=tick))
            continue
        if h == 'CATLOGICAL':
            d['instrs'].append(dict(op='CATLOGICAL', kind=tok[1], power=int(tok[2]), tick=tick))
            continue
        if h == 'RTDEC':
            kind = tok[1]
            ins = dict(op='RTDEC', kind=kind, id=int(tok[2]), tick=tick)
            if kind in ('LUT3', 'LUT2'):
                assert tok[3] == 'TABLE'
                tp = tok[4]
                ins['table'] = tp if os.path.isabs(tp) else os.path.join(base, tp)
                assert tok[5] == 'TARGETS'
                n = int(tok[6])
                ins['targets'] = [int(x) for x in tok[7:7 + n]]
                pos = 7 + n
                assert tok[pos] == 'SYN'
                r = int(tok[pos + 1])
                pos += 2
                syn = []
                for _ in range(r):
                    e, pos = parse_expr(tok, pos)
                    syn.append(e)
                ins['syn'] = syn
                req = []
                if pos < len(tok) and tok[pos] == 'REQ':
                    nq_ = int(tok[pos + 1])
                    pos += 2
                    for _ in range(nq_):
                        e, pos = parse_expr(tok, pos)
                        req.append(e)
                ins['req'] = req
            else:
                assert tok[3] == 'MODE'
                ins['mode'] = tok[4]
                nb = int(tok[6])
                pos = 7
                blocks = []
                for _ in range(nb):
                    assert tok[pos] == 'BLOCK'
                    n = int(tok[pos + 1])
                    qs = [int(x) for x in tok[pos + 2:pos + 2 + n]]
                    pos += 2 + n
                    checks = []
                    for _ in range(n - 1):
                        e, pos = parse_expr(tok, pos)
                        checks.append(e)
                    blocks.append(dict(qubits=qs, checks=checks))
                ins['blocks'] = blocks
            d['instrs'].append(ins)
            continue
        if h in ALL_OPS:
            v = [int(x) for x in tok[1:]]
            ins = dict(op=h, targets=v, tick=tick, block=in_block)
            if h in QMEAS or h in TMEAS:
                ins['recs'] = list(range(nrec, nrec + len(v)))
                nrec += len(v)
                if pending_link is not None:
                    ins['link'] = pending_link
                    pending_link = None
            d['instrs'].append(ins)
            continue
        raise IRError('unknown PIR line: %s' % line)
    d['nrec'] = nrec
    d['nloc'] = nloc
    d['ntick'] = tick + 1
    return d
