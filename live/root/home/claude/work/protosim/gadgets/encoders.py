"""Encoders and four-encoder verified-ancilla factories for qutrit CSS codes (protosim agent G2).

Port of thresh/steane/circuits.py (thresh_spec.md Sec. 6) to protosim op names (TR, TRX, TSUM, TSUMI, TM,
TMX). Frame conventions are those of thresh_spec.md Sec. 1 (SUM c t: x_t += x_c, z_c -= z_t).

Encoders
  zero: RREF of H_X, pivots TRX, the rest TR, then TSUM (entry 1) or TSUMI (entry 2) from each pivot
        to the other qutrits of its row. Output |0>_L = sum_{g in row H_X} |g>.
  plus: RREF of H_Z, pivots TR, the rest TRX, entry G[i][j] = 1 gives TSUMI(j -> p_i), 2 gives TSUM(j -> p_i)
        (image of the swapped code's |0> encoder under F^n without the F layer). Output |+>_L.
  Gates are scheduled in Delta ticks by Konig edge colouring of the pivot/non-pivot graph.

Factories (verified ancillas, four encoders, postselected), local ticks:
  plus (blocks A1..A4):  L0 resets | L1..LD encoders | TSUM(A2->A1), TSUM(A4->A3) | TMX A2, A4 |
                         TSUM(A1->A3) | TM A3.
                         Accept iff H_X m = 0 and x_L.m = 0 on A2 and on A4, and H_Z m' = 0 on A3. Output A1.
  zero (blocks B1..B4):  L0 resets | encoders | TSUM(B1->B2), TSUM(B3->B4) | TM B2, B4 | TSUM(B3->B1) |
                         TMX B3. Accept iff H_Z m = 0 and z_L.m = 0 on B2 and on B4, and H_X m' = 0 on B3.
                         Output B1.
  Depth D + 5 local ticks (Golay 10, QR-19 15, colour 9).
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, '..', 'codes'))
from codetools import arrays, rref3, nullspace3, rank3  # noqa: E402


def bipartite_edge_colouring(edges, nL, nR):
    """Colour the edges of a simple bipartite graph with Delta colours (Konig). Port of thresh."""
    deg = [0] * nL + [0] * nR
    for u, v in edges:
        deg[u] += 1
        deg[nL + v] += 1
    D = max(deg) if edges else 0
    atL = [dict() for _ in range(nL)]
    atR = [dict() for _ in range(nR)]
    col = {}
    for (u, v) in edges:
        a = next(c for c in range(D) if c not in atL[u])
        b = next(c for c in range(D) if c not in atR[v])
        if a not in atR[v]:
            atL[u][a] = v
            atR[v][a] = u
            col[(u, v)] = a
            continue
        path = []
        x, side, c = v, 'R', a
        while True:
            if side == 'R':
                if c not in atR[x]:
                    break
                y = atR[x][c]
                path.append((y, x, c))
                x, side = y, 'L'
            else:
                if c not in atL[x]:
                    break
                y = atL[x][c]
                path.append((x, y, c))
                x, side = y, 'R'
            c = b if c == a else a
        for (uu, vv, cc) in path:
            del atL[uu][cc]
            del atR[vv][cc]
        for (uu, vv, cc) in path:
            nc = b if cc == a else a
            atL[uu][nc] = vv
            atR[vv][nc] = uu
            col[(uu, vv)] = nc
        atL[u][a] = v
        atR[v][a] = u
        col[(u, v)] = a
    out = [col[e] for e in edges]
    seen = set()
    for (u, v), c in zip(edges, out):
        assert ('L', u, c) not in seen and ('R', v, c) not in seen
        seen.add(('L', u, c))
        seen.add(('R', v, c))
    return out, D


class Encoder:
    """Encoder of |0>_L (kind 'zero') or |+>_L (kind 'plus') on positions 0..n-1 of one block."""

    def __init__(self, code, kind):
        HX, HZ, xL, zL = arrays(code)
        n = HX.shape[1]
        self.kind, self.n = kind, n
        H = HX if kind == 'zero' else HZ
        G, piv = rref3(H)
        G = G[:len(piv)]
        self.G, self.piv = G, piv
        pivset = set(piv)
        self.nonpiv = [j for j in range(n) if j not in pivset]
        edges, coefs = [], []
        for i, p in enumerate(piv):
            for j in range(n):
                if j != p and G[i, j]:
                    edges.append((i, self.nonpiv.index(j)))
                    coefs.append(int(G[i, j]))
        cols, D = bipartite_edge_colouring(edges, len(piv), len(self.nonpiv))
        self.depth, self.ngates = D, len(edges)
        ticks = [[] for _ in range(D)]
        for (i, jj), c, g in zip(edges, cols, coefs):
            p, j = piv[i], self.nonpiv[jj]
            if kind == 'zero':
                ticks[c].append(('TSUM' if g == 1 else 'TSUMI', (p, j)))
            else:
                ticks[c].append(('TSUMI' if g == 1 else 'TSUM', (j, p)))
        self.ticks = [sorted(t, key=lambda o: o[1]) for t in ticks]
        if kind == 'zero':
            self.reset = [('TRX' if q in pivset else 'TR', q) for q in range(n)]
        else:
            self.reset = [('TR' if q in pivset else 'TRX', q) for q in range(n)]


def propagate(x, z, gate, tg):
    """Frame update (thresh_spec Sec. 1) in place on vectors x, z mod 3."""
    if gate == 'TSUM':
        c, t = tg
        x[t] = (x[t] + x[c]) % 3
        z[c] = (z[c] - z[t]) % 3
    elif gate == 'TSUMI':
        c, t = tg
        x[t] = (x[t] - x[c]) % 3
        z[c] = (z[c] + z[t]) % 3
    else:
        raise ValueError(gate)


def check_encoder_stabilizers(code, enc):
    """Heisenberg propagation of the initial stabilizers through the encoder; compare with the
    stabilizer group of |0>_L (row H_X X-type, row H_Z + z_L Z-type) or |+>_L."""
    HX, HZ, xL, zL = arrays(code)
    n = enc.n
    gens = []
    for g, q in enc.reset:
        x = np.zeros(n, dtype=np.int64)
        z = np.zeros(n, dtype=np.int64)
        if g == 'TR':
            z[q] = 1
        else:
            x[q] = 1
        gens.append((x, z))
    for tk in enc.ticks:
        for gate, tg in tk:
            for x, z in gens:
                propagate(x, z, gate, tg)
    Xs = [x for x, z in gens if not z.any()]
    Zs = [z for x, z in gens if not x.any()]
    if len(Xs) + len(Zs) != n:
        return False

    def same_span(A, B):
        ra, rb = rank3(A), rank3(B)
        return ra == rb and rank3(np.vstack([A, B])) == ra

    if enc.kind == 'zero':
        return bool(same_span(np.array(Xs), HX) and same_span(np.array(Zs), np.vstack([HZ, zL])))
    return bool(same_span(np.array(Xs), np.vstack([HX, xL])) and same_span(np.array(Zs), HZ))


def check_encoder_statevector(code, enc, nmax=12):
    """State-vector check for n <= nmax: output = uniform superposition over row(H_X) (|0>_L) or
    ker(H_Z) (|+>_L)."""
    HX, HZ, xL, zL = arrays(code)
    n = enc.n
    if n > nmax:
        return None
    vecs = [np.array([1., 0., 0.]) if g == 'TR' else np.ones(3) / np.sqrt(3) for g, q in enc.reset]
    psi = vecs[0]
    for v in vecs[1:]:
        psi = np.multiply.outer(psi, v)
    for tk in enc.ticks:
        for gate, (c, t) in tk:
            sh = 1 if gate == 'TSUM' else -1
            new = np.empty_like(psi)
            for a in range(3):
                sl = [slice(None)] * n
                sl[c] = a
                sub = psi[tuple(sl)]
                tax = t if t < c else t - 1
                new[tuple(sl)] = np.roll(sub, sh * a, axis=tax)
            psi = new
    supp = set(map(tuple, np.argwhere(np.abs(psi) > 1e-9)))
    B = rref3(HX)[0][:rank3(HX)] if enc.kind == 'zero' else nullspace3(HZ)
    exp = set()
    import itertools
    for coeffs in itertools.product(range(3), repeat=B.shape[0]):
        exp.add(tuple(int(t) for t in (np.array(coeffs) @ B) % 3))
    amps = np.abs(psi[tuple(np.array(sorted(supp)).T)])
    return bool(supp == exp and np.allclose(amps, amps[0]))


class Factory:
    """Four-encoder verified-ancilla factory on 4n local qutrits (block b, position j -> b*n + j).

    ticks: list of local ticks, each a list of (op, targets tuple); measurement ops have one target each
    and append one local record in tick order, target order.
    accept: list of acceptance forms, each a list of (coef, local record index); all must vanish.
    output: local qutrits of the output block (block 0) in code order."""

    def __init__(self, code, kind):
        HX, HZ, xL, zL = arrays(code)
        n = HX.shape[1]
        self.kind, self.n = kind, n
        enc = Encoder(code, kind)
        self.encoder = enc
        blk = [list(range(b * n, (b + 1) * n)) for b in range(4)]
        self.blocks = blk
        ticks = [[(g, (q + b * n,)) for b in range(4) for g, q in enc.reset]]
        for tk in enc.ticks:
            ticks.append([(g, (c + b * n, t + b * n)) for b in range(4) for g, (c, t) in tk])

        def T(b1, b2):
            return [('TSUM', (blk[b1][i], blk[b2][i])) for i in range(n)]

        if kind == 'zero':
            ticks.append(T(0, 1) + T(2, 3))
            ticks.append([('TM', (q,)) for q in blk[1] + blk[3]])
            ticks.append(T(2, 0))
            ticks.append([('TMX', (q,)) for q in blk[2]])
        else:
            ticks.append(T(1, 0) + T(3, 2))
            ticks.append([('TMX', (q,)) for q in blk[1] + blk[3]])
            ticks.append(T(0, 2))
            ticks.append([('TM', (q,)) for q in blk[2]])
        self.ticks = ticks
        rec = {}
        k = 0
        for tk in ticks:
            for g, tg in tk:
                if g in ('TM', 'TMX'):
                    rec[tg[0]] = k
                    k += 1
        self.nrec = k
        acc = []
        if kind == 'zero':
            for bb in (1, 3):
                for h in HZ:
                    acc.append([(int(h[i]), rec[blk[bb][i]]) for i in range(n) if h[i]])
                acc.append([(int(zL[i]), rec[blk[bb][i]]) for i in range(n) if zL[i]])
            for g in HX:
                acc.append([(int(g[i]), rec[blk[2][i]]) for i in range(n) if g[i]])
        else:
            for bb in (1, 3):
                for g in HX:
                    acc.append([(int(g[i]), rec[blk[bb][i]]) for i in range(n) if g[i]])
                acc.append([(int(xL[i]), rec[blk[bb][i]]) for i in range(n) if xL[i]])
            for h in HZ:
                acc.append([(int(h[i]), rec[blk[2][i]]) for i in range(n) if h[i]])
        self.accept = acc
        self.output = blk[0]
        self.depth = len(ticks)
        self.n_twoq = sum(1 for tk in ticks for g, tg in tk if g in ('TSUM', 'TSUMI'))


if __name__ == '__main__':
    sys.path.insert(0, os.path.join(HERE, '..', 'codes'))
    from codetools import load_code
    for nm in ('colour_7_1_3', 'golay_11_1_5', 'qr_19_1_6', 'qsurf_3x3'):
        code = load_code(nm)
        for kind in ('zero', 'plus'):
            enc = Encoder(code, kind)
            f = Factory(code, kind)
            print(nm, kind, 'pivots', enc.piv, 'depth', enc.depth, 'gates', enc.ngates,
                  'stab', check_encoder_stabilizers(code, enc), 'sv', check_encoder_statevector(code, enc),
                  'factory ticks', f.depth, 'two-qutrit gates', f.n_twoq, 'accept forms', len(f.accept))
