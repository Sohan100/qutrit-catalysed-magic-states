"""Qutrit rotated surface codes with d_X x d_Z data (protosim spec Sec. 2 and 7.2), agent G2.

Geometry follows thresh/circuits/surface.py with n_r = d_Z rows and n_c = d_X columns.

* Data (r, c), 0 <= r < n_r, 0 <= c < n_c, position q = r*n_c + c (code order), coordinate
  (x, y) = (c, r), row 0 on top (N = smaller r).
* Plaquette (i, j), -1 <= i <= n_r-1, -1 <= j <= n_c-1, covers NW (i,j), NE (i,j+1), SW (i+1,j),
  SE (i+1,j+1) where those lie in the grid. X type if i+j is even, Z type if odd. Bulk plaquettes have
  0 <= i <= n_r-2 and 0 <= j <= n_c-2. Weight-2 Z plaquettes sit on the top (i=-1) and bottom (i=n_r-1)
  rows (horizontal pairs), weight-2 X plaquettes on the left (j=-1) and right (j=n_c-1) columns
  (vertical pairs). Ancilla of plaquette (i, j) at (x, y) = (j+0.5, i+0.5).
* X check: X on its data (all exponents 1). Z check: Z^h with h_q = (-1)^(r_q + c_q), stored as 1 or 2.
* X_L = X on row 0 (weight n_c = d_X), Z_L = Z^h on column 0 (weight n_r = d_Z), x_L . z_L = h(0,0) = 1.
  X strings end on the left and right boundaries, Z strings on the top and bottom ones.
* Syndrome cycle (thresh schedule, one ancilla per check, 6 ticks): reset (TR on Z ancillas, TRX on
  X ancillas) | 4 gate ticks | TM on Z ancillas, TMX on X ancillas. Z check: TSUM (h=+1) or TSUMI (h=-1)
  from data to ancilla in the order NW, NE, SW, SE. X check: TSUM from ancilla to data in the order NW,
  SW, NE, SE. Hook errors of Z checks are horizontal Z pairs (perpendicular to the vertical Z_L), those
  of X checks vertical X pairs (perpendicular to the horizontal X_L).

Usage:  python3 qsurf.py [dXxdZ ...]     (default 3x3 5x3 5x5 7x3 3x5 7x5 7x7) writes qsurf_<dX>x<dZ>.json
"""
import json
import os
import sys
import time
from collections import deque

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from codetools import (arrays, check_code, contains_logical_support, has_logical_support,  # noqa: E402,F401
                       min_weight_logicals, propose_groups, groups_ok, rank3)

ORDER_Z = [(0, 0), (0, 1), (1, 0), (1, 1)]   # NW, NE, SW, SE as (di, dj)
ORDER_X = [(0, 0), (1, 0), (0, 1), (1, 1)]   # NW, SW, NE, SE
DIRNAME = {(0, 0): 'NW', (0, 1): 'NE', (1, 0): 'SW', (1, 1): 'SE'}


def layout(dX, dZ):
    """data {(r,c): q}, h {(r,c): +-1}, plaquettes (list of dicts with i, j, type, supp [(r,c)])."""
    nr, nc = dZ, dX
    data = {(r, c): r * nc + c for r in range(nr) for c in range(nc)}
    h = {(r, c): (1 if (r + c) % 2 == 0 else -1) for r in range(nr) for c in range(nc)}
    plaqs = []
    for i in range(-1, nr):
        for j in range(-1, nc):
            typ = 'X' if (i + j) % 2 == 0 else 'Z'
            bulk = 0 <= i <= nr - 2 and 0 <= j <= nc - 2
            if not bulk:
                if i in (-1, nr - 1) and 0 <= j <= nc - 2:
                    if typ != 'Z':
                        continue
                elif j in (-1, nc - 1) and 0 <= i <= nr - 2:
                    if typ != 'X':
                        continue
                else:
                    continue
            supp = [(i + a, j + b) for a in (0, 1) for b in (0, 1) if 0 <= i + a < nr and 0 <= j + b < nc]
            plaqs.append(dict(i=i, j=j, type=typ, supp=supp))
    return data, h, plaqs


def graph_min_weight_logicals(H, f, max_paths=200000):
    """Minimum-weight vectors v with H v = 0 and f.v != 0 for a check matrix whose columns have weight 1
    or 2 (a graph with one boundary node B: column weight 2 = edge between its two checks, weight 1 =
    edge to B). A minimum-weight nontrivial logical is a simple cycle through B (a Y junction or a second
    cycle only adds weight), so we enumerate simple B-to-B paths of increasing length, propagate the
    coefficients along the path and keep the paths with f.v != 0.
    Returns (d, list of vectors)."""
    H = np.array(H, dtype=np.int64) % 3
    r, n = H.shape
    colchecks = [list(np.nonzero(H[:, q])[0]) for q in range(n)]
    assert all(1 <= len(c) <= 2 for c in colchecks), 'not graph-like'
    B = r
    adj = [[] for _ in range(r + 1)]          # node -> [(edge q, other node)]
    for q, cs in enumerate(colchecks):
        if len(cs) == 2:
            adj[cs[0]].append((q, cs[1]))
            adj[cs[1]].append((q, cs[0]))
        else:
            adj[cs[0]].append((q, B))
            adj[B].append((q, cs[0]))
    dist = [None] * (r + 1)                   # BFS distance to B in edges
    dist[B] = 0
    dq = deque([B])
    while dq:
        u = dq.popleft()
        for q, v in adj[u]:
            if dist[v] is None:
                dist[v] = dist[u] + 1
                dq.append(v)
    for L in range(1, n + 1):
        out = []

        def dfs(u, path, pnodes, nodes):
            if len(out) > max_paths:
                raise RuntimeError('too many paths')
            for q, v in adj[u]:
                if q in path:
                    continue
                if v == B:
                    if len(path) + 1 == L:
                        out.append((path + [q], pnodes))
                    continue
                if v in nodes or dist[v] is None or len(path) + 1 + dist[v] > L:
                    continue
                dfs(v, path + [q], pnodes + [v], nodes | {v})

        dfs(B, [], [], frozenset())
        vecs = {}
        for path, pnodes in out:
            v = np.zeros(n, dtype=np.int64)
            v[path[0]] = 1
            # consecutive edges path[i], path[i+1] meet at check pnodes[i]:
            # H[u,e] v_e + H[u,g] v_g = 0, and the inverse of 1 is 1, of 2 is 2
            for i, (e, g) in enumerate(zip(path[:-1], path[1:])):
                u = pnodes[i]
                v[g] = (-H[u, e] * v[e] * H[u, g]) % 3
            if ((H @ v) % 3).any() or not (f @ v) % 3:
                continue
            for s in (1, 2):                     # both scalar multiples, deduplicated
                w = (s * v) % 3
                vecs[tuple(int(t) for t in w)] = w
        if vecs:
            return L, list(vecs.values())
    return None, []


def build_code(dX, dZ, verify=True, enumerate_logicals=True):
    """Code dict in the codes.json schema plus `geometry` (see module docstring)."""
    nr, nc = dZ, dX
    data, h, plaqs = layout(dX, dZ)
    n = nr * nc
    HX, HZ, checks = [], [], []
    for pi, p in enumerate(plaqs):
        row = np.zeros(n, dtype=np.int64)
        for rc in p['supp']:
            row[data[rc]] = 1 if p['type'] == 'X' else h[rc] % 3
        if p['type'] == 'X':
            ridx = len(HX)
            HX.append(row)
        else:
            ridx = len(HZ)
            HZ.append(row)
        order = ORDER_Z if p['type'] == 'Z' else ORDER_X
        sched = []
        for k, (di, dj) in enumerate(order):
            rc = (p['i'] + di, p['j'] + dj)
            if rc in data:
                q = data[rc]
                if p['type'] == 'Z':
                    gate = 'TSUM' if h[rc] == 1 else 'TSUMI'
                    sched.append(dict(tick=k, pos=q, dir=DIRNAME[(di, dj)], gate=gate, control='data'))
                else:
                    sched.append(dict(tick=k, pos=q, dir=DIRNAME[(di, dj)], gate='TSUM', control='anc'))
        checks.append(dict(type=p['type'], row=ridx, plaquette=[p['i'], p['j']],
                           support=[data[rc] for rc in p['supp']],
                           coeffs=[int(row[data[rc]]) for rc in p['supp']],
                           anc_xy=[p['j'] + 0.5, p['i'] + 0.5], schedule=sched))
    HX, HZ = np.array(HX), np.array(HZ)
    xL = np.zeros(n, dtype=np.int64)
    zL = np.zeros(n, dtype=np.int64)
    for c in range(nc):
        xL[data[(0, c)]] = 1
    for r in range(nr):
        zL[data[(r, 0)]] = h[(r, 0)] % 3
    ticks = [[] for _ in range(4)]
    for ci, ch in enumerate(checks):
        for s in ch['schedule']:
            ticks[s['tick']].append(dict(check=ci, type=ch['type'], pos=s['pos'], gate=s['gate'],
                                         control=s['control']))
    for k, tk in enumerate(ticks):     # every data qutrit at most once per tick
        ps = [e['pos'] for e in tk]
        assert len(ps) == len(set(ps)), 'schedule tick %d uses a data qutrit twice' % k
    name = 'qsurf_%dx%d' % (dX, dZ)
    code = dict(
        name=name, n=n, k=1, d=min(dX, dZ), dX=dX, dZ=dZ,
        HX=HX.tolist(), HZ=HZ.tolist(), xL=xL.tolist(), zL=zL.tolist(),
        source='protosim/codes/qsurf.py: qutrit rotated surface code, %d rows x %d columns, '
               'geometry and schedule of thresh/circuits/surface.py' % (nr, nc),
        distance_method='',
        geometry=dict(
            rows=nr, cols=nc,
            position='q = r*cols + c, coordinate (x, y) = (c, r), row 0 on top',
            data_rc=[[r, c] for r in range(nr) for c in range(nc)],
            data_xy=[[c, r] for r in range(nr) for c in range(nc)],
            h=[h[(r, c)] for r in range(nr) for c in range(nc)],
            checks=checks,
            X_checks=[ci for ci, ch in enumerate(checks) if ch['type'] == 'X'],
            Z_checks=[ci for ci, ch in enumerate(checks) if ch['type'] == 'Z'],
            xL_support='row 0', zL_support='column 0 (exponents h)',
            schedule=dict(
                Z_order=['NW', 'NE', 'SW', 'SE'], X_order=['NW', 'SW', 'NE', 'SE'],
                cycle='reset tick (TR on Z ancillas, TRX on X ancillas), 4 gate ticks, measure tick '
                      '(TM on Z ancillas, TMX on X ancillas)',
                Z_gate='TSUM (h=+1) or TSUMI (h=-1), control = data, target = ancilla',
                X_gate='TSUM, control = ancilla, target = data',
                ticks=ticks),
        ),
    )
    if verify:
        chk = check_code(code)
        assert chk['ok'], chk
        code['checks_passed'] = chk
        res = {}
        for kind, (H, f) in (('X', (HZ, zL)), ('Z', (HX, xL))):
            d, vecs = graph_min_weight_logicals(H, f)
            sups = sorted(set(tuple(int(i) for i in np.nonzero(v)[0]) for v in vecs))
            res[kind] = dict(d=d, supports=sups, num_vectors=len(vecs), method='graph')
            # brute-force cross-check where the kernel is small enough
            kdim = n - rank3(H)
            if kdim <= 14:
                bf = min_weight_logicals(code, kind, method='kernel')
                assert bf['d'] == d and bf['supports'] == sups, (kind, bf['d'], d)
                res[kind]['method'] = 'graph, cross-checked by exhaustive enumeration of ker H (3^%d)' % kdim
        assert res['X']['d'] == dX and res['Z']['d'] == dZ, (res['X']['d'], res['Z']['d'])
        code['distance_method'] = ('dX: ' + res['X']['method'] + '; dZ: ' + res['Z']['method'])
        if enumerate_logicals:
            for kind in ('X', 'Z'):
                code['min_weight_%s_logical_supports' % kind] = [list(s) for s in res[kind]['supports']]
                code['num_min_weight_%s_logical_supports' % kind] = len(res[kind]['supports'])
                code['num_min_weight_%s_logicals' % kind] = res[kind]['num_vectors']
    return code


def write_code(dX, dZ, outdir=HERE):
    t0 = time.time()
    code = build_code(dX, dZ)
    path = os.path.join(outdir, '%s.json' % code['name'])
    with open(path, 'w') as f:
        json.dump([code], f, indent=None, separators=(',', ':'))
    return path, code, time.time() - t0


def main(argv):
    sizes = argv or ['3x3', '5x3', '5x5', '7x3', '3x5', '7x5', '7x7']
    for s in sizes:
        dX, dZ = (int(v) for v in s.split('x'))
        path, code, dt = write_code(dX, dZ)
        c = code['checks_passed']
        print('%s n=%d rX=%d rZ=%d k=%d dX=%d dZ=%d nonfactoring=%s minX=%d minZ=%d (%.1fs) -> %s' % (
            code['name'], code['n'], c['rX'], c['rZ'], c['k'], code['dX'], code['dZ'], c['non_factoring'],
            code['num_min_weight_X_logical_supports'], code['num_min_weight_Z_logical_supports'], dt,
            os.path.basename(path)))


if __name__ == '__main__':
    main(sys.argv[1:])
