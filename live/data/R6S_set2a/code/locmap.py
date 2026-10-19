"""Engine noise-location map of a PIR (agent R6S): loc -> (op, main tick, PIR line, targets, rate, in_block), with
the numbering of engine/src/circuit.h (every noise line in PIR order holds nt / arity consecutive locations, arity 2
for TDEP2, QDEP2, HDEP2), as R3S's census_locs.py.  Also the roles of the qudits: catalyst data, Steane block
qutrits (Z or X type), BB data, column qubits, fan-out copies.
    from locmap import LocMap; L = LocMap(pir); L.desc(loc)"""
import json

NOISE2 = {'TDEP2', 'QDEP2', 'HDEP2'}
NOISE1 = {'TDEP1', 'TXERR', 'TZERR', 'QDEP1', 'QXERR', 'QZERR'}


class LocMap:
    def __init__(self, pir):
        lines = open(pir).read().splitlines()
        self.lines = lines
        data = []
        for l in lines:
            if l.startswith('CATALYST '):
                data = [int(x) for x in l.split()[4:] if not x.startswith('init')]
                break
        self.cat = data
        self.catpos = {q: j for j, q in enumerate(data)}
        blk = {'Z': set(), 'X': set()}
        pend = None
        for l in lines:
            f = l.split()
            if f and f[0] == 'QLINK_CATBLOCK':
                pend = f[1]
            elif f and f[0] in ('TM', 'TMX') and pend is not None:
                blk[pend].update(int(x) for x in f[1:])
                pend = None
        self.blk = blk
        self.locs = []          # (op, tick, line_no, targets tuple, rate, inblk)
        self.gtick = []         # global tick of each location (every TICK line counts, as steanepost2.Timeline)
        tick = -1
        gt = -1
        inblk = False
        for ln, l in enumerate(lines):
            f = l.split()
            if not f or f[0].startswith('#'):
                continue
            op = f[0]
            if op == 'OFFLINE_BEGIN':
                inblk = True
                continue
            if op == 'OFFLINE_END':
                inblk = False
                continue
            if op == 'TICK':
                gt += 1
                if not inblk:
                    tick += 1
                continue
            if op in NOISE1 or op in NOISE2:
                r = float(f[1])
                tg = [int(x) for x in f[2:]]
                ar = 2 if op in NOISE2 else 1
                for i in range(0, len(tg), ar):
                    self.locs.append((op, tick, ln, tuple(tg[i:i + ar]), r, inblk))
                    self.gtick.append(gt)

    def role(self, op, q):
        if op.startswith('T') or (op == 'HDEP2'):
            pass
        return q

    def qrole_t(self, t):
        """role of a qutrit id"""
        if t in self.catpos:
            return 'cat%d' % self.catpos[t]
        if t in self.blk['Z']:
            return 'blkZ'
        if t in self.blk['X']:
            return 'blkX'
        return 'qt%d' % t

    def desc(self, loc):
        op, tick, ln, tg, r, inb = self.locs[loc]
        if op.startswith('T'):
            who = ','.join(self.qrole_t(t) for t in tg)
        elif op == 'HDEP2':
            who = 'q%d,%s' % (tg[0], self.qrole_t(tg[1]))
        else:
            who = ','.join('q%d' % q for q in tg)
        return '%s t%d g%d L%d [%s] r=%g%s' % (op, tick, self.gtick[loc], ln, who, r, ' BLOCK' if inb else '')


if __name__ == '__main__':
    import sys
    L = LocMap(sys.argv[1])
    print(len(L.locs), 'locations')
