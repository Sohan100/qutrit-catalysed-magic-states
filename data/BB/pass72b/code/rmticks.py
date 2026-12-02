"""Count compiled ticks that hold a noisy reset or measurement (each one costs every idle live qudit the 2p resonator
error under SI1000's global rule), and the qutrit idle-noise weight of the catalyst data, in a PIR.
    python rmticks.py <pir> [...]"""
import json
import sys

RM = ('R', 'RX', 'M', 'MX', 'TR', 'TRX', 'TM', 'TMX')
for pir in sys.argv[1:]:
    meta = json.load(open(pir[:-4] + '.meta.json'))
    tn = meta['qutrit_names']
    catd = set(i for i, n in enumerate(tn) if n.startswith('cat.d'))
    ticks, rm, cur = 0, 0, False
    w_cat = 0.0
    p = None
    for L in open(pir):
        s = L.split()
        if not s:
            continue
        if s[0] == 'TICK':
            ticks += 1
            rm += cur
            cur = False
        elif s[0] in RM:
            cur = True
        elif s[0] in ('TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2'):
            r = float(s[1])
            tg = [int(x) for x in s[2:]]
            if s[0] == 'HDEP2':
                tg = tg[1::2]
            w_cat += r * sum(1 for x in tg if x in catd)
    rm += cur
    print('%s: compiled ticks %d, ticks with a reset or measurement %d, catalyst-data noise weight %.4f' % (
        pir.split('/')[-1], ticks, rm, w_cat))
