"""Check 4 (rare paths): a stuck copy (X on a copy right after its fan-out, C-hat on part of a layer, resolved by
random coset outcomes) with its flag silenced, run with many seeds so that coset outcomes of probability ~1/100 show.

    python3 rare.py <design> <per> <seed>

Silencer A: measurement error on the copy's flag record (Q-free, the pairs_py domain).
Silencer B: X on the column qubit between the two unfans, which flips only the later copy's flag and stays on the
column (Q-touching through the real-time decoder or the next layer, the engine-pair domain where rule C applies).
"""
import collections
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vpir import Pir  # noqa: E402
import vrun  # noqa: E402

design, per, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
src = vrun.pir_path(design)
P = Pir(src)
txt = open(src).read()
branchq = {}
for line in txt.split('\n'):
    s = line.split()
    if s and s[0] == 'BRANCHQ':
        branchq[int(s[1])] = int(s[2])
w = len(branchq)
# CC controls per (gate, r)
ccs = collections.defaultdict(list)       # (r) -> list of (tick, fline, control, target)
for (t, op, a, fl) in P.ops:
    if op == 'CC':
        for j in range(0, len(a), 3):
            ccs[int(a[j])].append((t, fl, int(a[j + 1]), int(a[j + 2])))
cxs = [(t, fl, int(a[j]), int(a[j + 1])) for (t, op, a, fl) in P.ops if op == 'CX' for j in range(0, len(a), 2)]
ms = [(t, fl, int(q)) for (t, op, a, fl) in P.ops if op == 'M' for q in a]
lists, meta = [], []
for r in range(w):
    col = branchq[r]
    allcc = sorted(ccs[r])
    half = len(allcc) // 2
    for g, layer in enumerate((allcc[:half], allcc[half:])):
        copies = sorted(set(c for _, _, c, _ in layer if c != col))
        info = {}
        for c in copies:
            mine = [x for x in layer if x[2] == c]
            f0, f1 = min(x[1] for x in mine), max(x[1] for x in mine)
            fan = max((x for x in cxs if x[2] == col and x[3] == c and x[1] < f0), key=lambda x: x[1])
            unf = min((x for x in cxs if x[2] == col and x[3] == c and x[1] > f1), key=lambda x: x[1])
            m = min((x for x in ms if x[2] == c and x[1] > unf[1]), key=lambda x: x[1])
            info[c] = dict(fan=fan, unf=unf, m=m)
        late = max(copies, key=lambda c: info[c]['unf'][1])
        early = [c for c in copies if c != late][0]
        if info[early]['unf'][1] >= info[late]['unf'][1]:
            continue
        L_fan = [L for L in P.locs if L['op'] == 'QDEP2' and L['q'] == (col, late) and L['fline'] > info[late]['fan'][1]][0]
        L_meas = [L for L in P.locs if L['op'] == 'QXERR' and L['q'] == (late,) and L['fline'] < info[late]['m'][1]
                  and L['tick'] == info[late]['m'][0]][0]
        L_col = [L for L in P.locs if L['op'] == 'QDEP2' and L['q'] == (col, early) and L['fline'] > info[early]['unf'][1]][0]
        stuck = '@%d 0 0 1 0' % L_fan['loc']
        for sil, lab in (('@%d 1 0' % L_meas['loc'], 'A meas error on flag'),
                         ('@%d 1 0 0 0' % L_col['loc'], 'B X on column between unfans')):
            lists.append([stuck, sil])
            meta.append(dict(gate=g, r=r, col=col, copy=late, silencer=lab, stuck_tick=L_fan['tick'],
                             sil_tick=(L_meas if lab[0] == 'A' else L_col)['tick'], faults=[stuck, sil]))
print(len(lists), 'pairs')
tag = 'rare_%s_s%d' % (design, seed)
shots = vrun.run_multi(src, lists, per, seed, tag)
fit = sorted(glob.glob('%s/studies/LADDER/out/%s_SD6_0.001/*.jsonl.gz' % (vrun.BASE, design)))[0]
D = vrun.Dec(src, vrun.QPRIOR['SD6'], fit, '%s/runs/f1_%s.json' % (vrun.VER, design))
d = D.decode(shots)
lid = d['s'] // per
fail = d['ok'] & (1 - d['F'] > 1e-6)
res = []
for k, m in enumerate(meta):
    sel = lid == k
    m = dict(m, n=int(sel.sum()), accepted=int(d['ok'][sel].sum()), acc_fail=int(fail[sel].sum()),
             F=sorted(set(np.round(d['F'][sel & fail], 3).tolist())),
             g=sorted(set(np.round(d['g'][sel & fail], 1).tolist()))[:8])
    res.append(m)
    print('gate %d r %d copy %d %-30s acc %d/%d fail %d F %s g %s' % (m['gate'], m['r'], m['copy'], m['silencer'],
                                                                   m['accepted'], m['n'], m['acc_fail'], m['F'], m['g']))
json.dump(dict(design=design, per=per, seed=seed, lists=res), open('%s/runs/%s.json' % (vrun.VER, tag), 'w'), indent=1)
os.remove(shots)
