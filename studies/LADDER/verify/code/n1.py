"""Check 1: the N1 class (X-type fault on a boundary catalyst data qutrit right before its first gate-2 CC, plus masks
on that qutrit's Z-check readouts in gate 2). Our own construction, production engine and decoder.

    python3 n1.py <design> <seed> [per]

Writes verify/runs/n1_<design>.json.
"""
import glob
import itertools
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vpir import Pir  # noqa: E402
import vrun  # noqa: E402

design = sys.argv[1]
seed = int(sys.argv[2])
per = int(sys.argv[3]) if len(sys.argv) > 3 else 256
src = vrun.pir_path(design)
P = Pir(src)
cat = P.cat_data
code = json.load(open(src[:-4] + '.catalyst.json'))[0]
HZ = code['HZ']
zchecks = [tuple(j for j, v in enumerate(r) if v) for r in HZ]
boundary = [j for j in range(code['n']) if sum(1 for s in zchecks if j in s) == 1]

# catalyst readouts: (group, tick, type, support) -> ancilla, and the TM line
reads = []
pend = None
for (t, op, a, fl) in P.ops:
    if op == 'QLINK_CAT':
        pend = (a[0], a[1], tuple(sorted(int(x.split(':')[0]) for x in a[2:])))
    elif op in ('TM', 'TMX') and pend is not None:
        reads.append(dict(group=pend[0], typ=pend[1], supp=pend[2], tick=t, anc=int(a[0]), fline=fl))
        pend = None
# CC ticks per catalyst qutrit, in order; gate boundaries from branch bit 0 restarts
cc = {}
for (t, op, a, fl) in P.ops:
    if op == 'CC':
        for j in range(0, len(a), 3):
            cc.setdefault(int(a[j + 2]), []).append((t, int(a[j])))
w = max(b for v in cc.values() for _, b in v) + 1
groups = sorted(set(r['group'] for r in reads), key=lambda g: min(r['tick'] for r in reads if r['group'] == g))
gtick = {g: min(r['tick'] for r in reads if r['group'] == g) for g in groups}


def first_gate2_cc(qt):
    seq = cc[qt]
    assert len(seq) == 2 * w, (qt, seq)
    return seq[w][0]


g2_start = min(first_gate2_cc(cat[j]) for j in range(code['n']))
g2_reads = [g for g in groups if gtick[g] > g2_start]
pre = [g for g in groups if gtick[g] < g2_start]
print('design', design, 'w', w, 'boundary', boundary, 'gate-2 readouts', g2_reads, 'last pre-gate-2 readout', pre[-1])


def mask_loc(group, supp):
    r = [x for x in reads if x['group'] == group and x['typ'] == 'Z' and x['supp'] == supp]
    assert len(r) == 1
    r = r[0]
    L = [L for L in P.locs if L['op'] == 'TXERR' and L['q'] == (r['anc'],) and L['tick'] == r['tick']
         and L['fline'] < r['fline']]
    assert len(L) == 1, (group, supp, L)
    return L[0], r


lists, meta = [], []
for j in (boundary[0], boundary[2], boundary[-1]):
    qt = cat[j]
    t1 = first_gate2_cc(qt)
    xl = [L for L in P.locs if L['op'] == 'TDEP1' and L['q'] == (qt,) and L['tick'] == t1 - 1]
    assert len(xl) == 1, (j, t1)
    xl = xl[0]
    supp = [s for s in zchecks if j in s][0]
    masks = {g: mask_loc(g, supp) for g in g2_reads}
    for xe in (1, 2):
        xf = '@%d %d 0' % (xl['loc'], xe)
        lists.append([xf])
        meta.append(dict(q=j, xexp=xe, xtick=xl['tick'], xloc=xl['loc'], masks=[], weight=1))
        for nm in (1, 2):
            if nm > len(g2_reads):
                continue
            for gs in itertools.combinations(g2_reads, nm):
                for vals in itertools.product((1, 2), repeat=nm):
                    fl = [xf] + ['@%d %d 0' % (masks[g][0]['loc'], v) for g, v in zip(gs, vals)]
                    lists.append(fl)
                    meta.append(dict(q=j, xexp=xe, xtick=xl['tick'], xloc=xl['loc'], weight=1 + nm,
                                     masks=[[g, masks[g][1]['anc'], masks[g][0]['loc'], masks[g][0]['tick'], v]
                                            for g, v in zip(gs, vals)]))
# one variant with a reset-error mask (TXERR after the TR of the ancilla in the readout's cycle) on the first boundary qutrit
j = boundary[0]
qt = cat[j]
supp = [s for s in zchecks if j in s][0]
g = g2_reads[0]
r = mask_loc(g, supp)[1]
rl = [L for L in P.locs if L['op'] == 'TXERR' and L['q'] == (r['anc'],) and gtick[g] - 6 < L['tick'] < r['tick']]
xl = [L for L in P.locs if L['op'] == 'TDEP1' and L['q'] == (qt,) and L['tick'] == first_gate2_cc(qt) - 1][0]
if rl:
    others = [mask_loc(gg, supp) for gg in g2_reads[1:len(g2_reads) - 1]]
    for vals in itertools.product((1, 2), repeat=1 + len(others)):
        fl = ['@%d 1 0' % xl['loc'], '@%d %d 0' % (rl[0]['loc'], vals[0])] + \
             ['@%d %d 0' % (o[0]['loc'], v) for o, v in zip(others, vals[1:])]
        lists.append(fl)
        meta.append(dict(q=j, xexp=1, xtick=xl['tick'], xloc=xl['loc'], weight=len(fl), reset_mask=True,
                         masks=[[g, r['anc'], rl[0]['loc'], rl[0]['tick'], vals[0]]] +
                               [[o[1]['group'], o[1]['anc'], o[0]['loc'], o[0]['tick'], v] for o, v in zip(others, vals[1:])]))

tag = 'n1_%s' % design
shots = vrun.run_multi(src, lists, per, seed, tag)
fit = sorted(glob.glob('%s/studies/LADDER/out/%s_SD6_0.001/*.jsonl.gz' % (vrun.BASE, design)))[0]
D = vrun.Dec(src, vrun.QPRIOR['SD6'], fit, '%s/runs/f1_%s.json' % (vrun.VER, design))
r = D.decode(shots)
lid = r['s'] // per
res = []
for k, m in enumerate(meta):
    sel = lid == k
    okk = r['ok'][sel]
    F = r['F'][sel]
    g = r['g'][sel]
    fail = okk & (1 - F > 1e-6)
    m = dict(m)
    m.update(n=int(sel.sum()), accepted=int(okk.sum()), acc_fail=int(fail.sum()),
             F_values=sorted(set(round(float(x), 4) for x in F[fail])),
             blind85=int((fail & (g >= 85)).sum()),
             g_min=float(g[fail].min()) if fail.any() else None, g_max=float(g[fail].max()) if fail.any() else None,
             faults=lists[k])
    res.append(m)
    print('q%d x%d w%d masks %-40s acc %4d/%d fail %4d F %s blind(>=85dB) %d g %s..%s' % (
        m['q'], m['xexp'], m['weight'], ['%s:%d' % (a[0], a[4]) for a in m['masks']], m['accepted'], m['n'],
        m['acc_fail'], m['F_values'], m['blind85'], m['g_min'], m['g_max']))
json.dump(dict(design=design, seed=seed, per=per, w=w, g2_reads=g2_reads, boundary=boundary, fit_chunk=fit,
               lists=res), open('%s/runs/%s.json' % (vrun.VER, tag), 'w'), indent=1)
