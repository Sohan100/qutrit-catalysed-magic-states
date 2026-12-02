"""Reviewer: summary of sigcheck.py over all locations of one PIR.

    python sigsum.py <noise> <out json>
"""
import collections
import glob
import json
import sys

import numpy as np

noise, jout = sys.argv[1], sys.argv[2]
fs = sorted(glob.glob('tmp/sig/%s.*.npz' % noise), key=lambda f: int(f.split('.')[-2]))
parts = [np.load(f, allow_pickle=True) for f in fs]
loc = np.concatenate([d['loc'] for d in parts])
st = np.concatenate([d['status'] for d in parts])
rate = np.concatenate([d['rate'] for d in parts])
prt = np.concatenate([d['part'] for d in parts])
ct = np.concatenate([d['ctrue'] for d in parts])
demp = np.concatenate([d['demp'] for d in parts])
nd = int(parts[0]['nd'])
syn = np.concatenate([np.unpackbits(d['syn'], axis=1)[:, :nd] for d in parts])
names = {-1: 'rejected', 0: 'no detector, class 0', 1: 'no detector, logical', 2: 'match', 3: 'same detectors, other class',
         4: 'not a single mechanism'}
out = dict(noise=noise, faults=int(len(st)), locations=int(len(np.unique(loc))))
out['count'] = {names[s]: int((st == s).sum()) for s in names}
out['rate'] = {names[s]: float(rate[st == s].sum()) for s in names}
byp = {}
for pp in sorted(set(prt.tolist())):
    m = prt == pp
    byp[pp] = {names[s]: [int((m & (st == s)).sum()), round(float(rate[m & (st == s)].sum()), 5)] for s in names
               if (m & (st == s)).any()}
out['by_part'] = byp
# examples of the bad kinds
ex = []
for s in (1, 3, 4):
    for i in np.flatnonzero(st == s)[:15]:
        ex.append(dict(kind=names[s], loc=int(loc[i]), part=str(prt[i]), rate=float(rate[i]), ctrue=int(ct[i]),
                       dets=np.flatnonzero(syn[i]).tolist()))
out['examples'] = ex
# per signature: engine rate (accepted faults with this signature and class) against the DEM probability
m = st == 2
keys = collections.defaultdict(float)
dp = {}
for i in np.flatnonzero(m):
    k = (np.packbits(syn[i]).tobytes(), int(ct[i]))
    keys[k] += rate[i]
    dp[k] = demp[i]
ratio = np.array([dp[k] / v for k, v in keys.items()])
w = np.array([v for v in keys.values()])
o = np.argsort(ratio)
cw = np.cumsum(w[o]) / w.sum()
out['dem_over_engine_rate'] = dict(signatures=len(keys),
                                   weighted_quantiles={q: float(ratio[o][np.searchsorted(cw, q)]) for q in
                                                       (0.01, 0.05, 0.25, 0.5, 0.75, 0.95, 0.99)},
                                   share_of_rate_with_ratio_below_0p5=float(w[ratio < 0.5].sum() / w.sum()),
                                   share_of_rate_with_ratio_below_0p9=float(w[ratio < 0.9].sum() / w.sum()))
# the heaviest X-type-only mechanisms (outer data Z errors between X rounds): DEM probabilities
json.dump(out, open(jout, 'w'), indent=1)
print(json.dumps({k: v for k, v in out.items() if k != 'examples'}, indent=1))
print(json.dumps(out['examples'][:12]))
