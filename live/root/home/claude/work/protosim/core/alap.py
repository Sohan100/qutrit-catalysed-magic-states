"""As-late-as-possible resets (SD6 redesign, c22).

alap_resets(c) moves every noisy reset of an ancilla-like qudit to the tick just before the qudit's next gate, when the
qudit does nothing in between.  Under SD6 a live qudit idles at the full rate p in every tick, so a reset that waits
for its first gate costs one idle fault location per waiting tick.  After the move the qudit is not live in those
ticks (core/ir.py liveness starts at the reset), and the writer adds no idle noise there.

The move keeps the circuit's logic: a reset followed only by waiting is the same state as a later reset.  It skips
  - resets that are noiseless, carry a link, or sit in a noiseless tick,
  - qudits touched by offline blocks, allocations, classical control, real-time decoders or catalyst-logical ops in the
    range (all of these count as events, so the next event must be an ordinary gate),
  - resets followed by a measurement, a reset or an allocation (nothing to wait for),
  - the catalyst data qutrits unless include_catalyst is set,
  - qudits listed in exclude ((module, id) pairs).
Returns a summary dict (number of moved resets and ticks saved per module).
"""
from collections import defaultdict

from .ir import Op, QRESET, TRESET, QMEAS, TMEAS


def _events(c):
    ev = defaultdict(list)       # (module, id) -> [(tick, kind, op)]
    for t, ops in c._ticks.items():
        for op in ops:
            if op.name in QRESET or op.name in TRESET:
                k = 'reset'
            elif op.name in QMEAS or op.name in TMEAS:
                k = 'meas'
            else:
                k = 'op'
            for key in op.qudits():
                ev[key].append((t, k, op))
    for t, items in c._before.items():
        for it in items:
            if it[0] == 'CQ':
                for rec, q in it[2]:
                    ev[('Q', int(q))].append((t, 'op', None))
    for t, items in c._after.items():
        for it in items:
            if it[0] == 'CATLOGICAL' and c.catalyst:
                for a in c.catalyst['data']:
                    ev[('T', int(a))].append((t, 'op', None))
            elif it[0] == 'RTDEC':
                dec = it[1]
                if dec['kind'] in ('LUT3', 'LUT2'):
                    m = 'T' if dec['kind'] == 'LUT3' else 'Q'
                    for a in dec['targets']:
                        ev[(m, int(a))].append((t, 'op', None))
                else:
                    for b in dec['blocks']:
                        for a in b['qubits']:
                            ev[('Q', int(a))].append((t, 'op', None))
    for t, lst in c._allocs.items():
        for key in lst:
            ev[tuple(key)].append((t, 'alloc', None))
    return ev


def alap_resets(c, modules=('Q', 'T'), include_catalyst=False, exclude=()):
    ev = _events(c)
    blocked = set()
    for t, blks in c._blocks.items():
        for b in blks:
            blocked |= set(b.qudits())
    if c.catalyst and not include_catalyst:
        blocked |= {('T', int(a)) for a in c.catalyst['data']}
    blocked |= {tuple(x) for x in exclude}
    moves = defaultdict(set)     # op -> set of targets that leave it
    adds = defaultdict(list)     # (tick, name) -> [target]
    saved = defaultdict(int)
    nmoved = defaultdict(int)
    for key, lst in ev.items():
        if key[0] not in modules or key in blocked:
            continue
        lst.sort(key=lambda e: e[0])
        for i, (t, k, op) in enumerate(lst):
            if k != 'reset' or op is None or op.noiseless or op.link is not None or t in c._noiseless_ticks:
                continue
            if any(e[0] == t and e[2] is not op for e in lst):
                continue
            later = [e for e in lst[i + 1:] if e[0] > t]
            if not later:
                continue
            tn, kn, _ = later[0]
            if kn != 'op' or tn <= t + 1:
                continue
            target = tn - 1
            if any(tt in c._noiseless_ticks for tt in range(t + 1, tn)):
                continue
            moves[op].add(key[1])
            adds[(target, op.name)].append(key[1])
            saved[key[0]] += target - t
            nmoved[key[0]] += 1
    for t in list(c._ticks):
        keep = []
        for op in c._ticks[t]:
            if op in moves:
                tg = tuple(a for a in op.targets if a not in moves[op])
                if not tg:
                    continue
                op.targets = tg
            keep.append(op)
        c._ticks[t] = keep
    for (t, name), tg in sorted(adds.items()):
        c._seq += 1
        c._ticks[t].append(Op(name, tuple(sorted(tg)), None, False, None, c._seq))
    return dict(moved={m: nmoved[m] for m in nmoved}, ticks_saved={m: saved[m] for m in saved})
