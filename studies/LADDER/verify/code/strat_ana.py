"""Summary of the strat k=2 runs (strat2.py): score distribution of the failing pairs, Poisson limits, and for o7c33
the route of every failing pair in the exact agent's reduction (Q-free member, kept engine pair, or discarded by a
rule: a discarded failing pair would be a counterexample to their rules).

    python3 strat_ana.py <design> [<design> ...]
"""
import collections
import json
import math
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vrun  # noqa: E402
from vpir import Pir  # noqa: E402

X = vrun.BASE + '/studies/LADDER/exact/runs/o7c33_SD6'
out = {}
for design in sys.argv[1:]:
    R = json.load(open('%s/runs/s2all_%s.json' % (vrun.VER, design)))
    P = Pir(vrun.pir_path(design))
    N, ek = R['N'], R['e_k_over_pk']
    fails = R['fails']
    o = dict(N=N, nloc=R['nloc'], e2_over_p2=ek, n_fail=len(fails), A2=len(fails) / N * ek,
             A2_95=[ek * x / N for x in (max(len(fails) - 1.96 * math.sqrt(len(fails)), 0),
                                         len(fails) + 1.96 * math.sqrt(len(fails)) + 2)])
    for G in (15, 30, 45, 60, 85):
        m = sum(1 for f in fails if f['g'] >= G)
        o['n_ge%d' % G] = m
        o['A2_ge%d' % G] = m / N * ek
        o['A2_ge%d_95up' % G] = (3.0 if m == 0 else m + 1.96 * math.sqrt(m) + 2) / N * ek
    o['F_values'] = dict(collections.Counter(round(f['F'], 3) for f in fails))
    o['g_hist_5dB'] = R['hist_fail']
    o['max_g'] = max((f['g'] for f in fails), default=None)
    top = sorted(fails, key=lambda f: -f['g'])[:12]
    o['top'] = [dict(g=round(f['g'], 1), gX=round(f['gX'], 1), gZ=round(f['gZ'], 1), F=round(f['F'], 3),
                     faults=[(P.locs[x[0]]['op'], P.locs[x[0]]['tick'], P.locs[x[0]]['q'], x[1:]) for x in f['fl']])
                for f in top]
    if design == 'o7c33':
        idx = json.load(open(X + '/singles.idx.json'))
        qtype = json.load(open(X + '/c3.cands3.json'))['qtype']
        kept = set(tuple(sorted(p)) for p in json.load(open(X + '/c4.cands4.json'))['pairs'])
        key = {(e[0], tuple(e[1:5])): j for j, e in enumerate(idx)}
        route = collections.Counter()
        bad = []
        for f in fails:
            js = [key.get((x[0], tuple(x[1:5]))) for x in f['fl']]
            if None in js:
                route['unmatched'] += 1
                continue
            a, b = sorted(js)
            if qtype[a] == 'free' or qtype[b] == 'free':
                route['Q-free member (pairs_py)'] += 1
            elif (a, b) in kept:
                route['kept engine pair'] += 1
            else:
                route['DISCARDED by a rule'] += 1
                bad.append(dict(f=f, j=[a, b]))
        o['route'] = dict(route)
        o['discarded_failing'] = bad
    out[design] = o
    print(design, json.dumps({k: v for k, v in o.items() if k not in ('top', 'discarded_failing')}))
    for t in o['top']:
        print('   ', t)
json.dump(out, open('%s/runs/strat_ana.json' % vrun.VER, 'w'), indent=1)
