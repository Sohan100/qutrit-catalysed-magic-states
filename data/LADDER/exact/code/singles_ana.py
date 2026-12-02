"""LADDER exact: footprints of the single faults (multi mode, foot=1, recf=1) and their tl2s acceptance.

    python3 singles_ana.py <pir> <q> <f1 json> <singles.idx.json> <singles.jsonl> <out npz/json stem>
Writes <stem>.sig.json: per fault j: footprint classes, number of distinct paths, acceptance fraction over the samples,
and (for accepted samples) F and g from the production decoder.
"""
import collections, json, os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dec import Dec  # noqa: E402

pir, q, f1, idxp, shots, stem = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5], sys.argv[6]
idx = json.load(open(idxp))
rows = [json.loads(l) for l in open(shots)]
D = Dec(pir, q, f1)
keep, r = D.run(rows, decode_all=False)
assert len(keep) == len(rows)
ok = r['ok']
F = np.ones(len(rows))
g = np.full(len(rows), np.nan)
F[r['sel']] = r['F']
g[r['sel']] = r['g']
per = collections.Counter(d['j'] for d in rows)
out = {}
cls = collections.Counter()
for i, d in enumerate(rows):
    j = d['j']
    e = out.setdefault(j, dict(ft=set(), paths=set(), acc=0, n=0, fail=0, Fmin=1.0, gmax_fail=None, lam=set()))
    ft = d.get('ft', '').split()
    e['ft'].update(t[0] for t in ft)
    e['paths'].add(d['ph'])
    e['n'] += 1
    e['lam'].add(d.get('lam'))
    if ok[i]:
        e['acc'] += 1
        if 1 - F[i] > 1e-6:
            e['fail'] += 1
            e['Fmin'] = min(e['Fmin'], float(F[i]))
            e['gmax_fail'] = max(e['gmax_fail'] or -1, float(g[i]))
res = []
for j in sorted(out):
    e = out[j]
    kind = ''.join(sorted(e['ft'])) or 'free'
    op = idx[j][6]
    cls[(op, kind, e['acc'] > 0, e['fail'] > 0)] += 1
    res.append(dict(j=j, loc=idx[j][0], p=idx[j][1:5], rf=idx[j][5], op=op, tick=idx[j][7], q=idx[j][8], kind=kind,
                    npath=len(e['paths']), acc=e['acc'] / e['n'], fail=e['fail'] / e['n'], Fmin=e['Fmin'],
                    gfail=e['gmax_fail']))
json.dump(res, open(stem + '.sig.json', 'w'))
print('faults', len(res), 'shots', len(rows), 'accepted shots', int(ok.sum()), 'failing accepted shots',
      int(np.sum(ok & (1 - F > 1e-6))))
print('op, footprint, accepted in some sample, fails in some sample: count')
for k in sorted(cls):
    print(k, cls[k])
