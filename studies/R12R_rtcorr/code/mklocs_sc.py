"""R12R2: stuck-copy location set of an s8f-family PIR (copies used once per reset, 3 CC layers per use).
For every use of a copy (R c ... CX col c ... CC x3 ... CX col c ... M c): every noise location on the copy from its reset
to its last CC of that use, plus every location on the 9 catalyst data qutrits from the first CC of that use to the next
catalyst measurement tick (TM/TMX on a catalyst ancilla).  Prints the location ids (engine order, code/ploc.py).
    python3 mklocs_sc.py <pir> <out locs file> [cat window extra ticks after the measurement, default 0]"""
import sys, json
sys.path.insert(0, '@QCAT_ROOT@/studies/R12R_rtcorr/code')
from ploc import locs
pir, outf = sys.argv[1], sys.argv[2]
extra = int(sys.argv[3]) if len(sys.argv) > 3 else 0
m = json.load(open(pir[:-4] + '.meta.json'))
qn, tn = m['qubit_names'], m['qutrit_names']
copies = [i for i, n in enumerate(qn) if '_c' in n]
cat_data = [i for i, n in enumerate(tn) if n.startswith('cat.d')]
cat_anc = set(i for i, n in enumerate(tn) if n.startswith('cat.a') or n.startswith('cat.b'))
tick = -1
ev = {c: [] for c in copies}      # (tick, kind)
cat_meas = []
for line in open(pir):
    tok = line.split('#')[0].split()
    if not tok:
        continue
    if tok[0] == 'TICK':
        tick += 1; continue
    op = tok[0]
    if op == 'R' or op == 'M':
        for x in tok[1:]:
            x = int(x)
            if x in ev:
                ev[x].append((tick, op))
    elif op == 'CC':
        a = [int(x) for x in tok[1:]]
        # triples (layer, control qubit, target qutrit)
        for j in range(0, len(a), 3):
            if a[j + 1] in ev:
                ev[a[j + 1]].append((tick, 'CC'))
    elif op in ('TM', 'TMX'):
        if any(int(x) in cat_anc for x in tok[1:]):
            cat_meas.append(tick)
cat_meas = sorted(set(cat_meas))
cwin = {c: [] for c in copies}; dwin = []
for c in copies:
    e = ev[c]; r0 = None; ccs = []
    for t, k in e:
        if k == 'R':
            r0 = t; ccs = []
        elif k == 'CC':
            ccs.append(t)
        elif k == 'M' and ccs:
            cwin[c].append((r0 if r0 is not None else -1, max(ccs)))
            nxt = [x for x in cat_meas if x >= max(ccs)]
            dwin.append((min(ccs), (nxt[0] if nxt else 10 ** 9) + extra))
            ccs = []
L = locs(pir)
sel = []
for l in L:
    q, t, op = l['q'], l['tick'], l['op']
    if op.startswith('Q'):
        qb = set(q); qt = set()
    elif op.startswith('T'):
        qb = set(); qt = set(q)
    else:  # HDEP2 (qubit, qutrit)
        qb = {q[0]}; qt = {q[1]}
    hit = False
    for c in copies:
        if c in qb and any(a <= t <= b for a, b in cwin[c]):
            hit = True
    if not hit and (qt & set(cat_data)) and any(a <= t <= b for a, b in dwin):
        hit = True
    if hit:
        sel.append(l['loc'])
open(outf, 'w').write('\n'.join(str(x) for x in sel) + '\n')
print('copies', len(copies), 'uses', sum(len(v) for v in cwin.values()), 'cat windows', len(dwin), 'locations', len(sel),
      'of', len(L), 'L_sel', round(sum(L[i]['rate'] for i in sel), 4))
