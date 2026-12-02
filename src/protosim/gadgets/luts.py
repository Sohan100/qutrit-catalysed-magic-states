"""Lookup-table decoders for qutrit CSS catalysts (RTDEC LUT3 tables), protosim agent G2.

Syndrome conventions (data syndromes, independent of how a circuit measures them):
  * corrects 'X': an X-type data error a (frame x) has syndrome s = H_Z a. The table maps s to a
    correction c = -e with e a minimum-weight vector with H_Z e = s. Apply as x_j += c_j.
  * corrects 'Z': a Z-type data error b (frame z) has syndrome s = H_X b. The table maps s to c = -f with
    H_X f = s of minimum weight. Apply as z_j += c_j.
A gadget turns its records into these data syndromes with the linear forms it passes to RTDEC
(for example the B block of a Steane round gives s = -H_X m_B, so its forms carry coefficient -h).

Table construction: breadth-first search over the 3^r syndromes with the 2n single-qutrit errors as
steps. The BFS depth of a syndrome is its minimum error weight (two steps on one qutrit merge into one
step), so every entry is a minimum-weight correction; ties are broken by the BFS order (qutrit index,
then exponent 1 before 2). Corrections are exact (logically correct) for every error of weight up to
t = floor((d-1)/2), and minimum-weight (best effort) beyond.

File format `protosim-LUT3-v1` (JSON):
  format, code, corrects ('X'|'Z'), n, r, rows (the check rows defining s), index (little-endian base 3:
  idx = sum_i s_i 3^i), dense (true), table (string of 3^r * n chars; entry idx is
  table[idx*n:(idx+1)*n], char j = c_j), weights (string of 3^r chars, the correction weight in base 36),
  t, d, max_weight (= covering radius), count_by_weight, apply ('x_j += c_j' or 'z_j += c_j').
Sparse variant for r > DENSE_MAX: dense false, entries {"<r chars s_0..s_{r-1}>": "<n chars>"} for every
syndrome of an error of weight <= sparse_wmax, default "zero" (missing syndrome: no correction).
"""
import itertools
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(ROOT, 'codes'))
from codetools import arrays, load_code  # noqa: E402

LUTDIR = os.path.join(HERE, 'luts')
DENSE_MAX = 13           # dense tables up to 3^13 = 1.6e6 syndromes
B36 = '0123456789abcdefghijklmnopqrstuvwxyz'


def _check_matrix(code, corrects):
    HX, HZ, xL, zL = arrays(code)
    if corrects == 'X':
        return HZ, zL, int(code.get('dX', code['d']))
    if corrects == 'Z':
        return HX, xL, int(code.get('dZ', code['d']))
    raise ValueError(corrects)


def bfs_table(H):
    """Dense min-weight table. Returns (err (3^r, n) int8 with H err = s(idx), weight (3^r,) int8)."""
    H = np.array(H, dtype=np.int64) % 3
    r, n = H.shape
    N = 3 ** r
    pow3 = (3 ** np.arange(r)).astype(np.int64)
    idx_all = np.arange(N, dtype=np.int64)
    digits = np.zeros((N, r), dtype=np.int8)
    tmp = idx_all.copy()
    for i in range(r):
        digits[:, i] = tmp % 3
        tmp //= 3
    gens = []                                   # (qutrit, value, syndrome trits)
    for q in range(n):
        for v in (1, 2):
            gens.append((q, v, ((v * H[:, q]) % 3).astype(np.int8)))
    dist = np.full(N, -1, dtype=np.int16)
    parent = np.full(N, -1, dtype=np.int64)
    gidx = np.full(N, -1, dtype=np.int32)
    dist[0] = 0
    frontier = np.array([0], dtype=np.int64)
    layers = [frontier]
    while len(frontier):
        fd = digits[frontier]
        new_nodes = []
        for gi, (q, v, gs) in enumerate(gens):
            nb = (((fd + gs[None, :]) % 3).astype(np.int64) @ pow3)
            fresh = dist[nb] == -1
            if not fresh.any():
                continue
            nbf, src = nb[fresh], frontier[fresh]
            u, first = np.unique(nbf, return_index=True)
            dist[u] = dist[frontier[0]] + 1
            parent[u] = src[first]
            gidx[u] = gi
            new_nodes.append(u)
        frontier = np.concatenate(new_nodes) if new_nodes else np.zeros(0, dtype=np.int64)
        if len(frontier):
            layers.append(frontier)
    assert (dist >= 0).all(), 'syndrome space not covered (H not full rank?)'
    err = np.zeros((N, n), dtype=np.int8)
    gq = np.array([g[0] for g in gens], dtype=np.int64)
    gv = np.array([g[1] for g in gens], dtype=np.int8)
    for lay in layers[1:]:
        err[lay] = err[parent[lay]]
        err[lay, gq[gidx[lay]]] = (err[lay, gq[gidx[lay]]] + gv[gidx[lay]]) % 3
    # odd symmetry e(-s) = -e(s): a wrong correction made from a flipped record is then undone exactly by
    # the next decoding of the opposite syndrome (ties broken differently could complete a logical)
    neg = (((-digits.astype(np.int64)) % 3) @ pow3)
    lo = idx_all < neg
    err[neg[lo]] = (-err[idx_all[lo]].astype(np.int64)) % 3
    # sanity: H err = s, minimum weight kept, odd symmetry
    chk = (err.astype(np.int64) @ H.T) % 3
    assert (chk == digits).all()
    assert ((err != 0).sum(axis=1) == dist).all()
    assert (((err[neg].astype(np.int64) + err) % 3) == 0).all()
    return err, dist.astype(np.int8)


def sparse_table(H, wmax):
    """{syndrome tuple: min-weight error} for every error of weight <= wmax."""
    H = np.array(H, dtype=np.int64) % 3
    r, n = H.shape
    out = {(0,) * r: np.zeros(n, dtype=np.int8)}
    for w in range(1, wmax + 1):
        for S in itertools.combinations(range(n), w):
            cols = H[:, S]
            for vals in itertools.product((1, 2), repeat=w):
                s = tuple(int(t) for t in (cols @ np.array(vals)) % 3)
                if s not in out:
                    e = np.zeros(n, dtype=np.int8)
                    e[list(S)] = vals
                    out[s] = e
                    out[tuple((-v) % 3 for v in s)] = ((-e.astype(np.int64)) % 3).astype(np.int8)  # odd symmetry
    return out


def lut_path(code_name, corrects):
    return os.path.join(LUTDIR, '%s_%s.json' % (code_name, corrects))


def build_lut(code, corrects, sparse_wmax=3, outdir=LUTDIR, force=False):
    """Write the table file for `code` and return its path (reuses an existing file unless force)."""
    os.makedirs(outdir, exist_ok=True)
    path = os.path.join(outdir, '%s_%s.json' % (code['name'], corrects))
    if os.path.exists(path) and not force:
        return path
    H, f, d = _check_matrix(code, corrects)
    r, n = H.shape
    t = (d - 1) // 2
    doc = dict(format='protosim-LUT3-v1', code=code['name'], corrects=corrects, n=int(n), r=int(r),
               rows=H.tolist(), d=d, t=t,
               syndrome=('s = H_Z a for an X-type data error a' if corrects == 'X'
                         else 's = H_X b for a Z-type data error b'),
               index='little-endian base 3: idx = sum_i s_i 3^i',
               apply=('x_j += c_j (mod 3) on target j' if corrects == 'X' else 'z_j += c_j (mod 3) on target j'))
    if r <= DENSE_MAX:
        err, wt = bfs_table(H)
        corr = (-err.astype(np.int64)) % 3
        doc['dense'] = True
        doc['table'] = ''.join(''.join(map(str, row)) for row in corr.tolist())
        doc['weights'] = ''.join(B36[w] for w in wt.tolist())
        doc['max_weight'] = int(wt.max())
        doc['count_by_weight'] = {str(w): int((wt == w).sum()) for w in range(int(wt.max()) + 1)}
        doc['exact_radius'] = t
    else:
        tab = sparse_table(H, sparse_wmax)
        doc['dense'] = False
        doc['default'] = 'zero'
        doc['sparse_wmax'] = sparse_wmax
        doc['entries'] = {''.join(map(str, s)): ''.join(str((-int(v)) % 3) for v in e)
                          for s, e in tab.items()}
        doc['exact_radius'] = min(t, sparse_wmax)
    with open(path, 'w') as fobj:
        json.dump(doc, fobj, separators=(',', ':'))
    return path


class LUT:
    """Python reader of a protosim-LUT3-v1 table (for post-processing and tests)."""

    def __init__(self, path):
        with open(path) as f:
            self.doc = json.load(f)
        self.n, self.r = self.doc['n'], self.doc['r']
        self.corrects = self.doc['corrects']
        self.rows = np.array(self.doc['rows'], dtype=np.int64)
        self.dense = self.doc['dense']
        if self.dense:
            buf = np.frombuffer(self.doc['table'].encode(), dtype=np.uint8) - ord('0')
            self.table = buf.reshape(3 ** self.r, self.n).astype(np.int64)
        else:
            self.entries = self.doc['entries']
        self.pow3 = (3 ** np.arange(self.r)).astype(np.int64)

    def correction(self, s):
        """Correction vector c (add to the frame component) for data syndrome s (length r)."""
        s = np.array(s, dtype=np.int64) % 3
        if self.dense:
            return self.table[int(s @ self.pow3)].copy()
        key = ''.join(map(str, s.tolist()))
        if key in self.entries:
            return np.array([int(ch) for ch in self.entries[key]], dtype=np.int64)
        return np.zeros(self.n, dtype=np.int64)

    def corrections(self, S):
        """Vectorised dense lookup: S (shots, r) -> (shots, n)."""
        S = np.array(S, dtype=np.int64) % 3
        if self.dense:
            return self.table[S @ self.pow3]
        return np.array([self.correction(s) for s in S], dtype=np.int64)


def build_all(names=('colour_7_1_3', 'golay_11_1_5', 'qr_19_1_6', 'qsurf_3x3', 'qsurf_5x3', 'qsurf_3x5',
                     'qsurf_5x5', 'qsurf_7x3'), force=False):
    out = {}
    for nm in names:
        code = load_code(nm)
        for corr in ('X', 'Z'):
            p = build_lut(code, corr, force=force)
            with open(p) as f:
                doc = json.load(f)
            out[(nm, corr)] = dict(path=p, r=doc['r'], dense=doc['dense'], t=doc['t'],
                                   max_weight=doc.get('max_weight'), count_by_weight=doc.get('count_by_weight'))
    return out


if __name__ == '__main__':
    import time
    t0 = time.time()
    names = sys.argv[1:] or None
    res = build_all(names) if names else build_all(force=True)
    for (nm, corr), v in res.items():
        print(nm, corr, 'r=%d dense=%s t=%d covering radius=%s counts=%s' % (
            v['r'], v['dense'], v['t'], v['max_weight'], v['count_by_weight']))
    print('%.1fs' % (time.time() - t0))
