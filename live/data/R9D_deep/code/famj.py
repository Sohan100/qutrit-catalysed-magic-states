# Family J (agent R8G_growth): joint pass-growth X chain cores from gfamJ.py.  count(fl, gcomps): N_k = sum over
# joint chains of e_k(all fired) - e_k(fired pass edges) - e_k(fired growth edges), from the engine fault log (pass)
# and the fired growth components (ids of the gfam component table).  sample(rng, k): one core, split into its pass
# part (engine force entries [loc, p0, p1, p2, p3]) and its growth part (growth component ids).
import itertools
from collections import defaultdict
import numpy as np


def esym(vals, k):
    e = [1.0] + [0.0] * k
    for v in vals:
        for j in range(k, 0, -1):
            e[j] += e[j - 1] * v
    return e[k]


class JFam:
    def __init__(self, d, gf):
        self.E = d['edges']; self.chains = [tuple(c) for c in d['chains']]
        self.R = {4: d['R4'], 5: d['R5']}; self.Rc = {4: np.array(d['Rc4']), 5: np.array(d['Rc5'])}
        self.side = np.array([0 if e['side'] == 'P' else 1 for e in self.E])
        self.pi = np.array([e['pi'] for e in self.E])
        self.pmap = {}
        for i, e in enumerate(self.E):
            for c in e['comps']:
                self.pmap[tuple(int(x) for x in c[:5])] = i
        g2j = {e['gedge']: i for i, e in enumerate(self.E) if e['side'] == 'G'}
        c_edge = gf['c_edge']
        self.gmap = {}                                  # growth component id -> J edge
        for cid in np.flatnonzero(c_edge >= 0):
            j = g2j.get(int(c_edge[cid]))
            if j is not None:
                self.gmap[int(cid)] = j
        self.gcomps = defaultdict(list)                 # J growth edge -> (component ids, cumulative probs)
        for cid, j in self.gmap.items():
            self.gcomps[j].append(cid)
        c_pr = gf['c_pr']
        self.gcum = {j: (np.array(v), np.cumsum(c_pr[v]) / c_pr[v].sum()) for j, v in self.gcomps.items()}
        self.pcum = {i: np.cumsum([c[5] for c in e['comps']]) / sum(c[5] for c in e['comps'])
                     for i, e in enumerate(self.E) if e['side'] == 'P'}
        self.inc = defaultdict(list)
        for ci, c in enumerate(self.chains):
            for e in c:
                self.inc[e].append(ci)

    def count(self, fl, gcomps):
        n = defaultdict(int)
        for f in fl:
            j = self.pmap.get(tuple(int(x) for x in f[:5]))
            if j is not None:
                n[j] += 1
        for c in gcomps:
            j = self.gmap.get(int(c))
            if j is not None:
                n[j] += 1
        out = {4: 0, 5: 0}
        if len(n) < 4:
            return out
        touched = defaultdict(list)
        for j, v in n.items():
            for ci in self.inc[j]:
                touched[ci].append((self.side[j], v))
        for ci, lst in touched.items():
            if len(lst) < 4:
                continue
            allv = [v for s, v in lst]; pv = [v for s, v in lst if s == 0]; gv = [v for s, v in lst if s == 1]
            for k in (4, 5):
                if len(allv) >= k:
                    out[k] += int(round(esym(allv, k) - esym(pv, k) - esym(gv, k)))
        return out

    def sample(self, rng, k):
        Rc = self.Rc[k]
        ci = min(int(np.searchsorted(np.cumsum(Rc), rng.random() * Rc.sum(), side='right')), len(Rc) - 1)
        c = self.chains[ci]
        subs = [S for S in itertools.combinations(c, k) if 0 < self.side[list(S)].sum() < k]
        w = np.array([np.prod(self.pi[list(S)]) for S in subs])
        S = subs[int(rng.choice(len(subs), p=w / w.sum()))]
        pp, gg = [], []
        for e in S:
            if self.side[e] == 0:
                cum = self.pcum[e]; j = min(int(np.searchsorted(cum, rng.random(), side='right')), len(cum) - 1)
                pp.append([int(x) for x in self.E[e]['comps'][j][:5]])
            else:
                ids, cum = self.gcum[e]; j = min(int(np.searchsorted(cum, rng.random(), side='right')), len(cum) - 1)
                gg.append(int(ids[j]))
        return pp, gg
