# Family Q (agent R8G_growth): outer-code X chain cores in the pass, built by gfamQ.py from the engine's single-fault
# census.  Q4 / Q5 = the multiset of (chain, 4- or 5-subset of its edges).  Used by fam_r7h.Families (loaded from
# <key>.q.json beside <key>.fam.json): R['Q4'], R['Q5'] per attempt, sample_Q4 / sample_Q5 (one core, components at
# distinct locations), count(fl) -> {'Q4': N4, 'Q5': N5}, N_k = sum over chains of e_k(n_e), n_e the logged faults
# whose (loc, Pauli) is a component of edge e.
import itertools
from collections import defaultdict
import numpy as np


def esym(vals, k):
    """elementary symmetric polynomial e_k of a short list"""
    e = [1.0] + [0.0] * k
    for v in vals:
        for j in range(k, 0, -1):
            e[j] += e[j - 1] * v
    return e[k]


class QFam:
    def __init__(self, d):
        self.edges = d['edges']
        self.chains = [tuple(c) for c in d['chains']]
        self.R = {'Q4': d['R4'], 'Q5': d['R5']}
        self.K = {'Q4': int(d.get('k4', 4)), 'Q5': int(d.get('k5', 5))}   # agent R9D_deep: subset sizes (L = 9: 5, 6)
        self.Rc = {'Q4': np.array(d['Rc4']), 'Q5': np.array(d['Rc5'])}
        self.cmap = {}                       # (loc, p0, p1, p2, p3) -> edge
        self.cprob = []
        for i, e in enumerate(self.edges):
            pr = []
            for c in e['comps']:
                self.cmap[tuple(int(x) for x in c[:5])] = i
                pr.append(c[5])
            pr = np.array(pr)
            self.cprob.append(np.cumsum(pr) / pr.sum())
        self.inc = defaultdict(list)         # edge -> chains holding it
        for ci, c in enumerate(self.chains):
            for e in c:
                self.inc[e].append(ci)
        self.loc_of = [[int(c[0]) for c in e['comps']] for e in self.edges]
        self.pe = np.array([sum(c[5] for c in e['comps']) for e in self.edges])

    def count(self, fl):
        n_e = defaultdict(int)
        for f in fl:
            e = self.cmap.get(tuple(int(x) for x in f[:5]))
            if e is not None:
                n_e[e] += 1
        out = {'Q4': 0, 'Q5': 0}
        k4, k5 = self.K['Q4'], self.K['Q5']
        if len(n_e) < k4:
            return out
        touched = defaultdict(list)
        for e, n in n_e.items():
            for ci in self.inc[e]:
                touched[ci].append(n)
        for ci, vals in touched.items():
            if len(vals) >= k4:
                out['Q4'] += int(round(esym(vals, k4)))
                if len(vals) >= k5:
                    out['Q5'] += int(round(esym(vals, k5)))
        return out

    def sample(self, rng, key):
        k = self.K[key]
        Rc = self.Rc[key]
        ci = int(np.searchsorted(np.cumsum(Rc), rng.random() * Rc.sum(), side='right'))
        ci = min(ci, len(Rc) - 1)
        c = self.chains[ci]
        subs = list(itertools.combinations(c, k))
        w = np.array([np.prod(self.pe[list(S)]) for S in subs])
        S = subs[int(rng.choice(len(subs), p=w / w.sum()))]
        while True:
            out = []
            for e in S:
                j = int(np.searchsorted(self.cprob[e], rng.random(), side='right'))
                j = min(j, len(self.cprob[e]) - 1)
                comp = self.edges[e]['comps'][j]
                out.append([int(x) for x in comp[:5]])
            if len(set(f[0] for f in out)) == len(out):
                return out
