"""Check 4 accounting: how many pairs of two Q-touching faults (distinct locations) exist for o7c33 SD6, against the
categories that cands3.py and cands4.py report (labels read from their files).

    python3 count_pairs.py
"""
import collections
import json
from math import comb

X = '@QCAT_ROOT@/studies/LADDER/exact/runs/o7c33_SD6'
idx = json.load(open(X + '/singles.idx.json'))
c3 = json.load(open(X + '/c3.cands3.json'))
qtype = c3['qtype']
nq = sum(1 for t in qtype if t != 'free')
per_loc = collections.Counter(idx[j][0] for j, t in enumerate(qtype) if t != 'free')
same = sum(comb(c, 2) for c in per_loc.values())
total = comb(nq, 2) - same
s = c3['summary']
print('faults', len(idx), 'Q-touching', nq, 'free', len(idx) - nq)
print('pairs of two Q-touching faults at distinct locations', total)
print('cands3 summary', s)
counted = s["rule W'"] + s['rule C'] + s['both touch Q'] + s['nonlinear decoder']
print('W\' + C + both touch Q + nonlinear decoder =', counted, '(nonlinear also holds pairs with a Q-free member)')
print('Q-touching pairs not in any reported category (dropped by the survivor filter, rule W) >=', total - counted)
