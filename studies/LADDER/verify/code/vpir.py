"""Independent PIR reader for the verification (verify/, Oct 25 2026).

Written from core/TRACE_FORMAT.md and protosim_spec.md section 4.6 only. Gives every noise location with its line
index, target index, flat location index, tick, op, rate and qudits, plus the gate/measurement ops per tick.

    P = Pir(path)
    P.locs            list of dicts: loc, line, target, tick, op, rate, q (tuple of qudit ids), kind ('q','t','h')
    P.ops             list of (tick, op, args) for every non-noise instruction
    P.zero_copy(dst)  writes a copy with every noise rate set to 0 (location numbering unchanged)
"""
import os
import re

NOISE = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')
TWO = ('QDEP2', 'TDEP2', 'HDEP2')

# Paulis of each channel, in the order we use (the engine's own order is irrelevant: we always give exponents)
def channel_paulis(op):
    if op == 'QDEP1':
        return [(x, z) for x in range(2) for z in range(2) if (x, z) != (0, 0)]
    if op == 'TDEP1':
        return [(x, z) for x in range(3) for z in range(3) if (x, z) != (0, 0)]
    if op == 'QXERR':
        return [(1, 0)]
    if op == 'QZERR':
        return [(0, 1)]
    if op == 'TXERR':
        return [(1, 0), (2, 0)]
    if op == 'TZERR':
        return [(0, 1), (0, 2)]
    if op == 'QDEP2':
        return [(a, b, c, d) for a in range(2) for b in range(2) for c in range(2) for d in range(2)
                if (a, b, c, d) != (0, 0, 0, 0)]
    if op == 'TDEP2':
        return [(a, b, c, d) for a in range(3) for b in range(3) for c in range(3) for d in range(3)
                if (a, b, c, d) != (0, 0, 0, 0)]
    if op == 'HDEP2':
        return [(a, b, c, d) for a in range(2) for b in range(2) for c in range(3) for d in range(3)
                if (a, b, c, d) != (0, 0, 0, 0)]
    raise ValueError(op)


class Pir:
    def __init__(self, path):
        self.path = path
        self.lines = open(path).read().split('\n')
        self.locs = []
        self.ops = []
        self.cat_data = []
        tick = -1
        nline = 0
        loc = 0
        for i, raw in enumerate(self.lines):
            s = raw.split('#')[0].split()
            if not s:
                continue
            op = s[0]
            if op == 'TICK':
                tick += 1
                continue
            if op == 'CATALYST':
                self.cat_data = [int(x) for x in s[4:] if not x.startswith('init')]
                continue
            if op in NOISE:
                rate = float(s[1])
                tg = [int(x) for x in s[2:]]
                if op in TWO:
                    groups = [tuple(tg[2 * j:2 * j + 2]) for j in range(len(tg) // 2)]
                else:
                    groups = [(x,) for x in tg]
                kind = 'h' if op == 'HDEP2' else ('t' if op.startswith('T') else 'q')
                for j, g in enumerate(groups):
                    self.locs.append(dict(loc=loc, line=nline, target=j, tick=tick, op=op, rate=rate, q=g,
                                          kind=kind, fline=i))
                    loc += 1
                nline += 1
                continue
            self.ops.append((tick, op, s[1:], i))
        self.nloc = loc
        self.nticks = tick + 1

    def zero_copy(self, dst):
        out = []
        for raw in self.lines:
            s = raw.split()
            if s and s[0] in NOISE:
                s[1] = '0'
                out.append(' '.join(s))
            else:
                out.append(raw)
        with open(dst, 'w') as f:
            f.write('\n'.join(out))


def fault_line(L, pauli):
    """Fault-file line for location dict L and exponent tuple pauli."""
    return '@%d %s' % (L['loc'], ' '.join(str(x) for x in pauli))
