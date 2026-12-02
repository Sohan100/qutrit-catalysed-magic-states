"""R12R2: targeted copy-catalyst location set (R8S's targeted test as a locs file): every noise location that touches a
catalyst qutrit (data or ancilla) or a copy qubit.   python3 mklocs_cc.py <pir> <out locs file>"""
import sys, json
sys.path.insert(0, '@QCAT_ROOT@/studies/R12R_rtcorr/code')
from ploc import locs
pir, outf = sys.argv[1], sys.argv[2]
m = json.load(open(pir[:-4] + '.meta.json'))
copies = set(i for i, n in enumerate(m['qubit_names']) if '_c' in n)
cat = set(i for i, n in enumerate(m['qutrit_names']) if n.startswith('cat.'))
sel = []
L = locs(pir)
for l in L:
    q, op = l['q'], l['op']
    if op.startswith('Q'):
        hit = bool(copies & set(q))
    elif op.startswith('T'):
        hit = bool(cat & set(q))
    else:
        hit = q[0] in copies or q[1] in cat
    if hit:
        sel.append(l['loc'])
open(outf, 'w').write('\n'.join(map(str, sel)) + '\n')
print('locations', len(sel), 'of', len(L), 'L_sel', round(sum(L[i]['rate'] for i in sel), 4))
