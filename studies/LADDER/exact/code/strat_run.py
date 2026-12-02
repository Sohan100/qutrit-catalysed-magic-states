"""LADDER exact, task 4: engine strat mode (exactly k faults per shot) on a location set, production acceptance and
decoder, failure rate per k-fault shot and the implied coefficient A_L = f_k e_k(o_L) / p^k.

    python3 strat_run.py <pir> <q> <f1 json> <locs file or 'all'> <k> <shots> <seed> <out stem> [gcut]
"""
import json, math, os, subprocess, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dec import Dec  # noqa: E402
from pirmap import PirMap  # noqa: E402

pir, q, f1, locs, k, shots, seed, stem = sys.argv[1:9]
gcut = float(sys.argv[9]) if len(sys.argv) > 9 else 85.0
k, shots, seed = int(k), int(shots), int(seed)
ENG = '@QCAT_ROOT@/studies/LADDER/exact/engine/protosim_x'
M = PirMap(pir)
p = float(json.load(open(pir[:-4] + '.protocol.json'))['p'])
if locs == 'all':
    L = [l['loc'] for l in M.locs if l['rate'] > 0]
    lk = []
else:
    L = [int(x) for x in open(locs).read().split()]
    lk = ['locs=' + locs]
o = np.array([M.locs[l]['rate'] / (1 - M.locs[l]['rate']) for l in L])
# elementary symmetric polynomial e_k(o)
e = np.zeros(k + 1)
e[0] = 1.0
for x in o:
    for i in range(k, 0, -1):
        e[i] += e[i - 1] * x
D = Dec(pir, float(q), f1)
CH = 200000
nacc = nfail = nhi = 0
infid = 0.0
fails = []
done = 0
while done < shots:
    ns = min(CH, shots - done)
    op = stem + '.tmp.jsonl'
    subprocess.check_call([ENG, pir, 'strat', 'k=%d' % k, 'shots=%d' % ns, 'seed=%d' % (seed + done), 'abort=1',
                           'logf=1', 'out=' + op] + lk, stdout=subprocess.DEVNULL)
    rows = [json.loads(l) for l in open(op)]
    os.remove(op)
    keep, r = D.run(rows)
    nacc += int(r['ok'].sum())
    bad = np.flatnonzero(1 - r['F'] > 1e-6)
    nfail += len(bad)
    for i in bad:
        d = keep[r['sel'][i]]
        fails.append(dict(F=float(r['F'][i]), g=float(r['g'][i]), fl=d.get('fl')))
        infid += float(1 - r['F'][i])
        if r['g'][i] >= gcut:
            nhi += 1
    done += ns
f = nfail / shots
A = f * e[k] / p ** k
res = dict(k=k, shots=shots, nloc=len(L), e_k_over_pk=float(e[k] / p ** k), accepted=nacc, fails=nfail,
           fails_g_ge_cut=nhi, gcut=gcut, f_k=f, A_L=A,
           A_L_poisson95=[float(max(0, nfail - 1.96 * math.sqrt(max(nfail, 1)))) / shots * e[k] / p ** k,
                          float(nfail + 1.96 * math.sqrt(max(nfail, 1)) + 2) / shots * e[k] / p ** k],
           A_L_hi=nhi / shots * e[k] / p ** k, infid_weighted_A_L=infid / shots * e[k] / p ** k, fail_list=fails[:500])
json.dump(res, open(stem + '.strat.json', 'w'))
print(json.dumps({x: y for x, y in res.items() if x != 'fail_list'}))
