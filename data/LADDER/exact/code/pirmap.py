"""LADDER exact: noise locations of a PIR in the engine's numbering, and the Pauli list of each channel.

    from pirmap import PirMap
    M = PirMap(pir_path)
    M.locs[i] = dict(loc, line, op, tick, q=(qudits), kind=('q'|'t'|'h'), rate)
    M.paulis(op) -> list of exponent tuples in the engine's channel order (noise_pauli)
    M.rf(loc) -> rate of one Pauli of that location (rate / number of Paulis)
"""
NOISE = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')
ARITY2 = ('QDEP2', 'TDEP2', 'HDEP2')
NPAULI = dict(QDEP1=3, QDEP2=15, QXERR=1, QZERR=1, TDEP1=8, TDEP2=80, TXERR=2, TZERR=2, HDEP2=35)


def pauli(op, k):
    """Engine noise_pauli: k-th Pauli (0-based) of a channel as exponents (p0, p1, p2, p3)."""
    p = [0, 0, 0, 0]
    if op == 'QDEP1':
        q = k + 1; p[0] = q & 1; p[1] = q >> 1
    elif op == 'QDEP2':
        q = k + 1; p[0] = q & 1; p[1] = (q >> 1) & 1; p[2] = (q >> 2) & 1; p[3] = (q >> 3) & 1
    elif op == 'QXERR':
        p[0] = 1
    elif op == 'QZERR':
        p[1] = 1
    elif op == 'TDEP1':
        q = k + 1; p[0] = q % 3; p[1] = q // 3
    elif op == 'TDEP2':
        q = k + 1; p[0] = q % 3; p[1] = (q // 3) % 3; p[2] = (q // 9) % 3; p[3] = (q // 27) % 3
    elif op == 'TXERR':
        p[0] = 1 + k
    elif op == 'TZERR':
        p[1] = 1 + k
    elif op == 'HDEP2':
        q = k + 1; p[0] = (q % 4) & 1; p[1] = (q % 4) >> 1; p[2] = (q // 4) % 3; p[3] = (q // 4) // 3
    return tuple(p)


class PirMap:
    def __init__(self, path):
        self.locs = []
        self.lines = []
        self.ticks = {}
        tick = -1
        nline = 0
        self.qubit_ops = {}
        for raw in open(path):
            f = raw.split()
            if not f or f[0].startswith('#'):
                continue
            if f[0] == 'TICK':
                tick += 1
                continue
            if f[0] in NOISE:
                op = f[0]
                rate = float(f[1])
                tg = [int(x) for x in f[2:]]
                ar = 2 if op in ARITY2 else 1
                kind = 'q' if op.startswith('Q') else ('t' if op.startswith('T') else 'h')
                for k in range(len(tg) // ar):
                    self.locs.append(dict(loc=len(self.locs), line=nline, target=k, op=op, tick=tick,
                                          q=tuple(tg[ar * k:ar * k + ar]), kind=kind, rate=rate))
                self.lines.append((op, tick, rate))
                nline += 1
        self.ntick = tick + 1

    @staticmethod
    def paulis(op):
        return [pauli(op, k) for k in range(NPAULI[op])]

    def rf(self, loc):
        L = self.locs[loc]
        return L['rate'] / NPAULI[L['op']]

    def fault_line(self, loc, p):
        L = self.locs[loc]
        n = 4 if L['op'] in ARITY2 else 2
        return '@%d %s' % (loc, ' '.join(str(x) for x in p[:n]))


if __name__ == '__main__':
    import sys, collections
    M = PirMap(sys.argv[1])
    print('locations', len(M.locs), 'ticks', M.ntick)
    c = collections.Counter(L['op'] for L in M.locs)
    print(dict(c))
    print('single faults', sum(NPAULI[L['op']] for L in M.locs if L['rate'] > 0))
