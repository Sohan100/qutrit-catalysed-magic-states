"""LADDER exact, task 1 for o7c33 SD6: explicit fault sets for each failure class, run through the engine (multi mode,
`per` seeds each) and the production acceptance and decoder.

    python3 ub_o7c33.py <pir> <q> <f1 json> <out json> [per]
"""
import json, os, sys, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pirmap import PirMap  # noqa: E402
from minimize import evaluate  # noqa: E402
from dec import Dec  # noqa: E402

pir, q, f1, outp = sys.argv[1:5]
per = int(sys.argv[5]) if len(sys.argv) > 5 else 256
M = PirMap(pir)


def loc(op, tick, qs):
    qs = tuple(qs)
    c = [L['loc'] for L in M.locs if L['op'] == op and L['tick'] == tick and L['q'] == qs]
    if len(c) != 1:
        raise KeyError((op, tick, qs, c))
    return c[0]


def idle(t, qt, x, z):
    """catalyst qutrit qt: TDEP1 at tick t (idle or one-qutrit gate noise), Pauli X^x Z^z"""
    return [loc('TDEP1', t, [qt]), x, z, 0, 0]


sets = collections.OrderedDict()
# class 1: X_L (row 0, exponents 1,1,1) made of three idle faults after catc4 (t45) and before gate 2 (t49)
sets['c1_XL_t46'] = [idle(46, 0, 1, 0), idle(46, 1, 1, 0), idle(46, 2, 1, 0)]
sets['c1_XLinv_t47'] = [idle(47, 0, 2, 0), idle(47, 1, 2, 0), idle(47, 2, 2, 0)]
sets['c1_XL_015_t46'] = [idle(46, 0, 1, 0), idle(46, 1, 1, 0), idle(46, 5, 2, 0)]
# class 1 variant: X_L completed across the last gate-1 layer (one part before layer 6)
sets['c1_XL_split_t36_t46'] = [idle(36, 0, 1, 0), idle(46, 1, 1, 0), idle(46, 2, 1, 0)]
# X_L between layers of gate 1 (after catc2, before layer 3): acts as Z on the first 3 columns
sets['c1_XL_gate1_r3_t23'] = [idle(23, 0, 1, 0), idle(23, 1, 1, 0), idle(23, 2, 1, 0)]
# X_L between layers 5 and 6 of gate 1 (after catc3 t34, before layer 6 t38): Z on the first 6 columns
sets['c1_XL_gate1_r6_t36'] = [idle(36, 0, 1, 0), idle(36, 1, 1, 0), idle(36, 2, 1, 0)]
# class 2: X on copy 98 (controls [0,1,7] in the gate-1 layer of column 6) after its fan-out (t37), flag 98 silenced by
# a measurement error (t43), then one catalyst fault completes an X_L component
stuck = [[loc('QDEP2', 37, [45, 98]), 0, 0, 1, 0], [loc('QXERR', 43, [98]), 1, 0, 0, 0]]
sets['c2_stuck98_only'] = list(stuck)
for nm, f in (('X2', idle(46, 2, 1, 0)), ('X2inv', idle(46, 2, 2, 0)), ('X5', idle(46, 5, 1, 0)),
              ('X5inv', idle(46, 5, 2, 0))):
    sets['c2_stuck98_' + nm] = stuck + [f]
# same with copy 97 (controls [3,6,8]) and the column qubit's group [2,4,5] is not a copy: only copies have flags
stuck97 = [[loc('QDEP2', 36, [45, 97]), 0, 0, 1, 0], [loc('QXERR', 43, [97]), 1, 0, 0, 0]]
for nm, f in (('X5', idle(46, 5, 1, 0)), ('X5inv', idle(46, 5, 2, 0)), ('X3', idle(46, 3, 1, 0)),
              ('X3inv', idle(46, 3, 2, 0))):
    sets['c2_stuck97_' + nm] = stuck97 + [f]
# stuck copy in the last gate-2 layer (copies 99 [3,6,8], 100 [0,1,7]), flag silenced: 2 faults
sets['c2_stuck99_g2last'] = [[loc('QDEP2', 72, [45, 99]), 0, 0, 1, 0], [loc('QXERR', 79, [99]), 1, 0, 0, 0]]
sets['c2_stuck100_g2last'] = [[loc('QDEP2', 73, [45, 100]), 0, 0, 1, 0], [loc('QXERR', 79, [100]), 1, 0, 0, 0]]
# new class N1: one X-type catalyst data error spanning every gate-2 layer, its Z-check deviations masked by measurement
# errors of that check's ancilla (check Z 0:1 1:2, ancillas 17 at catc5 t58 and 9 at catc6 t70)
for v1 in (1, 2):
    for v2 in (1, 2):
        sets['n1_X0_t46_mask58_%d_mask70_%d' % (v1, v2)] = [idle(46, 0, 1, 0), [loc('TXERR', 58, [17]), v1, 0, 0, 0],
                                                            [loc('TXERR', 70, [9]), v2, 0, 0, 0]]
sets['n1_X0_t46_nomask'] = [idle(46, 0, 1, 0)]
# new class N2: X-type data error made after catc5, spanning gate-2 layers 3..6, one mask at catc6
for v in (1, 2):
    sets['n2_X0_t60_mask70_%d' % v] = [idle(60, 0, 1, 0), [loc('TXERR', 70, [9]), v, 0, 0, 0]]
# the 2-fault failure found by minimizing production failure seed 200017 shot 66509
sets['min_pair_hdep_tdep'] = [[999, 0, 0, 0, 1], [2059, 0, 1, 0, 0]]
# coordinator's guess: X on column qubit 3 between its gate-1 and gate-2 layers (t30 idle) and a measurement error on a
# Z-check record that its real-time correction reads
sets['guess_X3_t30'] = [[loc('QDEP1', 30, [3]), 1, 0, 0, 0]]
# two catalyst Z_L (Z0 Z3^-1 Z6): one in gate 1 after catc2 (t23), one in gate 2 (t71, after catc6, before layer 6)
zl = lambda t, s: [idle(t, 0, 0, s), idle(t, 3, 0, (3 - s) % 3), idle(t, 6, 0, s)]
for s1 in (1, 2):
    for s2 in (1, 2):
        sets['zz_ZL_t23_%d_t71_%d' % (s1, s2)] = zl(23, s1) + zl(71, s2)
        sets['zz_ZL_t36_%d_t59_%d' % (s1, s2)] = zl(36, s1) + zl(59, s2)
sets['zz_ZL_t46_1'] = zl(46, 1)

names = list(sets)
D = Dec(pir, float(q), f1)
res = evaluate(pir, D, M, [sets[n] for n in names], per, outp + '.tmp')
out = []
for n, r in zip(names, res):
    c = collections.Counter(zip(r[2], r[3]))
    out.append(dict(name=n, faults=sets[n], rf=[M.rf(f[0]) for f in sets[n]], per=per, accfail=r[0] / per,
                    outcomes=sorted([[a, b, k / per] for (a, b), k in c.items()], key=lambda x: -x[2])))
    print('%-34s accfail %.4f  %s' % (n, r[0] / per, ' '.join('1-F=%g,g=%.1f:%.3f' % (a, b, k / per)
                                                              for (a, b), k in sorted(c.items(), key=lambda x: -x[1])[:5])))
json.dump(out, open(outp, 'w'), indent=1)
