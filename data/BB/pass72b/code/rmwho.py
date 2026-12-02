"""Which ops make each reset/measurement tick of a PIR (original ticks): colz ancillas, catalyst, copies, other.
    python rmwho.py <pir>"""
import json
import sys

pir = sys.argv[1]
meta = json.load(open(pir[:-4] + '.meta.json'))
prot = json.load(open(pir[:-4] + '.protocol.json'))
qn, tn = meta['qubit_names'], meta['qutrit_names']
outer = json.load(open(pir[:-4] + '.outer.json'))
import numpy as np
HZ = np.array(outer['HZ'])
colz_checks = set(int(a) for q in outer['column'] for a in np.flatnonzero(HZ[:, q]))
to = meta['tick_orig']
RM = ('R', 'RX', 'M', 'MX', 'TR', 'TRX', 'TM', 'TMX')
by = {}
k = -1
for L in open(pir):
    s = L.split()
    if not s:
        continue
    if s[0] == 'TICK':
        k += 1
        continue
    if s[0] in RM and k >= 0:
        t = to[k]
        for x in s[1:]:
            x = int(x)
            if s[0].startswith('T'):
                who = 'cat'
            else:
                n = qn[x]
                if n.startswith('o_z') and int(n[3:]) in colz_checks:
                    who = 'colz'
                elif n.startswith('o_'):
                    who = 'outer'
                elif '_c' in n:
                    who = 'copy'
                else:
                    who = 'other'
            by.setdefault(t, set()).add(who)
for t in sorted(by):
    print(t, ','.join(sorted(by[t])))
print('ticks with only colz resets/measurements:', sum(1 for t in by if by[t] == {'colz'}))
