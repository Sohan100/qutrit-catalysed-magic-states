"""R12R: CC layers and copy ops of a PIR. python3 cctab.py <pir> [copy name]"""
import sys, json
from collections import defaultdict
pir = sys.argv[1]
m = json.load(open(pir[:-4] + '.meta.json')); qn, tn = m['qubit_names'], m['qutrit_names']
tick = -1; cc = []; cops = defaultdict(list)
N = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')
for line in open(pir):
    t = line.split('#')[0].split()
    if not t: continue
    if t[0] == 'TICK': tick += 1; continue
    if t[0] == 'CC':
        xs = list(map(int, t[1:]))
        for r, q, u in zip(xs[0::3], xs[1::3], xs[2::3]): cc.append((tick, r, qn[q], tn[u]))
        continue
    if t[0] in N or t[0] in ('DET', 'RTDEC', 'QLINK_CAT', 'QLINK_OUTX', 'QLINK_FINAL', 'QLINK_CATBLOCK', 'CATLOGICAL'): continue
    if t[0][0] == 'T': continue
    if t[0] in ('R', 'RX', 'H', 'X', 'Z', 'M', 'MX'):
        for x in t[1:]:
            if '_c' in qn[int(x)]: cops[qn[int(x)]].append((tick, t[0]))
    elif t[0] in ('CX', 'CZ'):
        xs = list(map(int, t[1:]))
        for a, b in zip(xs[0::2], xs[1::2]):
            for u, v in ((a, b), (b, a)):
                if '_c' in qn[u]: cops[qn[u]].append((tick, t[0] + ':' + qn[v]))
by = defaultdict(list)
for tk, r, q, u in cc: by[(r, q)].append((tk, u))
for (r, q), lst in sorted(by.items(), key=lambda x: x[1][0][0]):
    print('col', r, q, ' '.join('%d>%s' % (tk, u.replace('cat.', '')) for tk, u in lst))
for c in sorted(cops):
    if len(sys.argv) < 3 or c == sys.argv[2]:
        print(c, ' '.join('%d:%s' % x for x in cops[c]))
