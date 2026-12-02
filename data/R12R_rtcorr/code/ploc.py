"""R12R: noise locations of a PIR in engine order.
    from ploc import locs; L = locs(pir)   # list of dict(loc, op, rate, q (tuple), tick, line)
    python3 ploc.py <pir> <loc> [<loc> ...]   prints the locations with qudit names and the ops of their tick
Location order: every noise op line in file order, one location per target (one-qudit channels) or per pair
(QDEP2, TDEP2, HDEP2).  Offline blocks are not supported (s10q and s8f have none)."""
import sys, json

ONE = ('QDEP1', 'QXERR', 'QZERR', 'TDEP1', 'TXERR', 'TZERR')
TWO = ('QDEP2', 'TDEP2', 'HDEP2')
PAULI = {'QDEP1': lambda p: 'XYZ'[[1, 0, 0, 1].index(0) if False else 0] if False else None}


def names(pir):
    m = json.load(open(pir[:-4] + '.meta.json'))
    return m['qubit_names'], m['qutrit_names']


def locs(pir):
    out = []
    tick = -1
    n = 0
    for ln, line in enumerate(open(pir)):
        tok = line.split('#')[0].split()
        if not tok:
            continue
        if tok[0] == 'TICK':
            tick += 1
            continue
        if tok[0] in ONE:
            r = float(tok[1])
            for x in tok[2:]:
                out.append(dict(loc=n, op=tok[0], rate=r, q=(int(x),), tick=tick, line=ln)); n += 1
        elif tok[0] in TWO:
            r = float(tok[1]); xs = [int(x) for x in tok[2:]]
            for a, b in zip(xs[0::2], xs[1::2]):
                out.append(dict(loc=n, op=tok[0], rate=r, q=(a, b), tick=tick, line=ln)); n += 1
        elif tok[0] in ('OFFLINE_BEGIN',):
            raise SystemExit('offline blocks not supported')
    return out


def pauli_str(op, p):
    if op in ('QDEP1', 'QXERR', 'QZERR'):
        return {(1, 0): 'X', (0, 1): 'Z', (1, 1): 'Y'}[(p[0], p[1])]
    if op == 'QDEP2':
        a = {(0, 0): 'I', (1, 0): 'X', (0, 1): 'Z', (1, 1): 'Y'}
        return a[(p[0], p[1])] + a[(p[2], p[3])]
    if op in ('TDEP1', 'TXERR', 'TZERR'):
        return 'X%dZ%d' % (p[0], p[1])
    if op == 'TDEP2':
        return 'X%dZ%d.X%dZ%d' % tuple(p)
    if op == 'HDEP2':
        a = {(0, 0): 'I', (1, 0): 'X', (0, 1): 'Z', (1, 1): 'Y'}
        return a[(p[0], p[1])] + '.X%dZ%d' % (p[2], p[3])
    return str(p)


if __name__ == '__main__':
    pir = sys.argv[1]
    L = locs(pir)
    qn, tn = names(pir)
    lines = open(pir).read().split('\n')
    print('locations', len(L))
    for a in sys.argv[2:]:
        l = L[int(a)]
        if l['op'].startswith('Q'):
            nm = [qn[x] for x in l['q']]
        elif l['op'].startswith('T'):
            nm = [tn[x] for x in l['q']]
        else:
            nm = [qn[l['q'][0]], tn[l['q'][1]]]
        # ops of the same tick
        i = l['line']
        while i > 0 and not lines[i].startswith('TICK'):
            i -= 1
        tl = lines[i]
        print(a, l['op'], l['rate'], nm, 'tick', l['tick'], '|', tl.strip()[:80])
