"""Low-weight undetectable mechanism sets of a LiftGap model (main session).

Enumerates the simple cycles of the X-sector decoding multigraph (regular detectors plus the boundary node B, one edge
per merged mechanism, detector-free mechanisms as one-edge cycles) up to a weight bound, with their label parity
s = 2*O + lambda, and sums x = p/(1-p) over the edges of each cycle.  The probability that the noise produces zero
syndrome with labels (O=1, lambda=0) is then, to leading order,

    P_undet = S[2] + S[1] * S[3]

with S[s] the summed weight of the cycles of parity s (one cycle of parity (1,0), or two cycles whose lambda flips
cancel).  This is the multiplicity-corrected floor that the min-weight gap calibration underestimates.

    from post.cycles import cycle_sums
    S, cyc = cycle_sums(lg, max_db=lg_min + 30)
"""
import math

import numpy as np


def cycle_sums(lg, max_db=None, extra_db=30.0, max_len=8):
    nr = lg.nr
    B = nr
    edges = []      # (u, v, t, w, x)
    free = []
    for (ds, o, l), p in lg.mech.items():
        p = min(max(p, 1e-300), 0.5 - 1e-12)
        w = math.log((1 - p) / p)
        x = p / (1 - p)
        t = 2 * o + l
        if len(ds) == 0:
            free.append((t, w, x))
            continue
        u, v = (ds[0], ds[1]) if len(ds) == 2 else (ds[0], B)
        edges.append((u, v, t, w, x))
    ln10 = math.log(10.0)
    cmin = min(lg.C[1:]) * 10 / ln10
    if max_db is None:
        # every cycle that can enter a leading term: up to the heavier of the lambda-odd classes and the
        # minimum logical, plus extra_db
        fin = [lg.C[s] for s in (1, 2, 3) if lg.C[s] < 1e299]
        max_db = max(max(fin) * 10 / ln10, lg.min_logical_db()) + extra_db
    wmax = max_db * ln10 / 10
    adj = [[] for _ in range(nr + 1)]
    for k, (u, v, t, w, x) in enumerate(edges):
        adj[u].append((v, k))
        adj[v].append((u, k))
    found = {}
    # simple cycles with smallest node s; DFS over nodes > s
    for s in range(nr + 1):
        stack = [(s, 0.0, 0, (), (s,))]
        while stack:
            node, wsum, par, eset, path = stack.pop()
            for nb, k in adj[node]:
                if k in eset:
                    continue
                w2 = wsum + edges[k][3]
                if w2 > wmax:
                    continue
                if nb == s and len(eset) >= 1:
                    key = frozenset(eset + (k,))
                    if key not in found:
                        found[key] = (par ^ edges[k][2], w2)
                    continue
                if nb <= s or nb in path or len(path) >= max_len:
                    continue
                stack.append((nb, w2, par ^ edges[k][2], eset + (k,), path + (nb,)))
    S = np.zeros(4)
    cyc = []
    for key, (par, w) in found.items():
        if par == 0:
            continue
        x = 1.0
        for k in key:
            x *= edges[k][4]
        S[par] += x
        cyc.append((par, w * 10 / ln10, sorted(key)))
    for t, w, x in free:
        if t and w <= wmax:
            S[t] += x
            cyc.append((t, w * 10 / ln10, ('free',)))
    cyc.sort(key=lambda c: c[1])
    return S, cyc, edges
