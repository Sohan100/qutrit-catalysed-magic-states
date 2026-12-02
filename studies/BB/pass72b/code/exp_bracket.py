"""Forced-fault check of the bracketed control-flip class: X on column qubit r just before the fan-out of its layer
and just after the unfan of that layer flips the controls of that layer only (a single-gate flip, which lambda
sees); doing it around the layer of each gate flips both gates, the data error cancels between the outer rounds and
lambda is unchanged.  python exp_bracket.py <pir> <q> <r>"""
import sys, json
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
from force72 import Forcer
pir, q, r = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
Fo = Forcer(pir, q)
prot = json.load(open(pir[:-4] + '.protocol.json'))
outer = json.load(open(pir[:-4] + '.outer.json'))
qcol = outer['data_ids'][outer['column'][r]]
lay = {(L['gate'], L['r']): L for L in prot['layers']}
busy = {}
def idle(tlo, thi, last=True):
    rng = range(thi - 1, tlo - 1, -1) if last else range(tlo, thi)
    for t in rng:
        L = Fo.noise_lines('QDEP1', t, qcol)
        if L:
            return t, L[0]
    return None
# X1 before the gate-1 fan-out, X2 after the gate-1 unfan, X3 before the gate-2 fan-out, X4 after the gate-2 unfan
g1, g2 = lay[(0, r)], lay[(1, r)]
x1 = idle(g1['tf'] - 6, g1['tf'])
x2 = idle(g1['t1'] + 2, g1['t1'] + 12, last=False)
x3 = idle(g2['tf'] - 6, g2['tf'])
x4 = idle(g2['t1'] + 2, g2['t1'] + 12, last=False)
print('column', r, 'qubit', qcol, 'gate-1 layer', g1['tf'], g1['t0'], g1['t1'], 'gate-2 layer', g2['tf'], g2['t0'], g2['t1'])
print('X ticks', [x[0] if x else None for x in (x1, x2, x3, x4)])
X = lambda x: (x[1][0], x[1][1], 1, 0)
for name, fl in (('X1 X2 (gate-1 flip)', [X(x1), X(x2)]), ('X3 X4 (gate-2 flip)', [X(x3), X(x4)]),
                 ('X2 X3 (two single-gate flips)', [X(x2), X(x3)]), ('X1 X4', [X(x1), X(x4)]),
                 ('X1 X2 X3 X4 (both gates)', [X(x1), X(x2), X(x3), X(x4)]), ('X1 X2 X3', [X(x1), X(x2), X(x3)])):
    res = Fo.run(fl, shots=30, seed=3, tag='br')
    print(name, json.dumps({k: (v if k != 'F' else sorted(set(v))) for k, v in res.items() if k not in ('nev', 'Fpsi_only')}),
          'events', sorted(set(res.get('nev', []))), flush=True)
