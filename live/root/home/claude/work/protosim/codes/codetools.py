"""GF(3) tools for qutrit CSS codes in the codes.json schema (protosim, agent G2).

A code is a dict with at least `n`, `HX`, `HZ`, `xL`, `zL`. Rows of HX are X-type checks X(h), rows of
HZ are Z-type checks Z(h), entries in {0,1,2}, and x_L . z_L = 1 (mod 3) (thresh/codes/README.md).

Main entry points
-----------------
load_code(name)                          code dict from protosim/codes/*.json or thresh/codes/codes.json
check_code(code)                         k, commutation, x_L.z_L, non-factoring, C-hat invariance
contains_logical_support(code, S)        True iff S contains the support of a nontrivial logical
                                         operator (X type, Z type or mixed)
min_weight_logicals(code, kind)          minimum weight and all minimum-weight supports of X- or Z-type
                                         nontrivial logicals
propose_groups(code, m)                  m groups of positions, none containing a logical support
                                         (the 'seq:m' grouping rule of protosim spec Sec. 7.2)

Why `contains_logical_support` is a rank test: a nontrivial X-type logical is a vector a with
H_Z a = 0 and z_L . a != 0 (ker H_Z = row H_X + span x_L, and z_L kills row H_X). One supported inside S
exists iff z_L[S] is not in the row space of H_Z[:, S], because ker(A)^perp = row(A). The Z type is the
same with H_X and x_L. A mixed logical X(a)Z(b) is nontrivial iff X(a) or Z(b) is, and its support
contains both supports, so the mixed case adds nothing.
"""
import glob
import itertools
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
THRESH_CODES = os.path.normpath(os.path.join(HERE, '..', '..', 'thresh', 'codes', 'codes.json'))

INV3 = np.array([0, 1, 2], dtype=np.int64)    # 1^-1 = 1, 2^-1 = 2


# ----------------------------------------------------------------------------------------- GF(3)

def rref3(A):
    """Reduced row echelon form over GF(3). Returns (R, pivots); R keeps all rows (zero rows last)."""
    R = np.array(A, dtype=np.int64) % 3
    if R.ndim == 1:
        R = R.reshape(1, -1)
    m, n = R.shape
    piv = []
    r = 0
    for c in range(n):
        if r >= m:
            break
        nz = np.nonzero(R[r:, c])[0]
        if len(nz) == 0:
            continue
        p = r + nz[0]
        if p != r:
            R[[r, p]] = R[[p, r]]
        R[r] = (R[r] * INV3[R[r, c]]) % 3
        col = R[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr):
            R[nzr] = (R[nzr] - np.outer(col[nzr], R[r])) % 3
        piv.append(c)
        r += 1
    return R, piv


def rank3(A):
    A = np.array(A)
    if A.size == 0:
        return 0
    return len(rref3(A)[1])


def nullspace3(A):
    """Basis (rows) of {x : A x = 0 mod 3}."""
    A = np.atleast_2d(np.array(A, dtype=np.int64)) % 3
    n = A.shape[1]
    R, piv = rref3(A)
    free = [c for c in range(n) if c not in piv]
    N = np.zeros((len(free), n), dtype=np.int64)
    for k, f in enumerate(free):
        N[k, f] = 1
        for i, p in enumerate(piv):
            N[k, p] = (-R[i, f]) % 3
    return N


def in_rowspace3(A, v):
    A = np.atleast_2d(np.array(A, dtype=np.int64))
    return rank3(np.vstack([A, np.array(v, dtype=np.int64).reshape(1, -1)])) == rank3(A)


def solve3(A, b):
    """One solution x of A x = b (mod 3), or None. Free variables are set to 0."""
    A = np.atleast_2d(np.array(A, dtype=np.int64)) % 3
    b = np.array(b, dtype=np.int64).reshape(-1, 1) % 3
    m, n = A.shape
    R, piv = rref3(np.hstack([A, b]))
    if n in piv:
        return None
    x = np.zeros(n, dtype=np.int64)
    for i, p in enumerate(piv):
        x[p] = R[i, n]
    return x


def right_inverse3(H):
    """P with H P = I (columns P[:, i] solve H x = e_i). H must have full row rank."""
    H = np.array(H, dtype=np.int64) % 3
    r, n = H.shape
    P = np.zeros((n, r), dtype=np.int64)
    for i in range(r):
        e = np.zeros(r, dtype=np.int64)
        e[i] = 1
        x = solve3(H, e)
        assert x is not None, 'H has dependent rows'
        P[:, i] = x
    return P


# ----------------------------------------------------------------------------------------- codes

def arrays(code):
    """(HX, HZ, xL, zL) as int64 arrays mod 3."""
    HX = np.array(code['HX'], dtype=np.int64) % 3
    HZ = np.array(code['HZ'], dtype=np.int64) % 3
    xL = np.array(code['xL'], dtype=np.int64) % 3
    zL = np.array(code['zL'], dtype=np.int64) % 3
    return HX, HZ, xL, zL


def _entries(path):
    with open(path) as f:
        data = json.load(f)
    if isinstance(data, dict) and 'codes' in data:
        data = data['codes']
    if isinstance(data, dict):
        data = [data] if 'HX' in data else [dict(v, name=k) for k, v in data.items()]
    return data


def load_code(name, path=None):
    """Code dict by name. Searches `path` if given, else protosim/codes/*.json, then thresh codes.json.
    The returned dict carries '_path' (the JSON file it came from)."""
    paths = [path] if path else sorted(glob.glob(os.path.join(HERE, '*.json'))) + [THRESH_CODES]
    for p in paths:
        if not p or not os.path.exists(p):
            continue
        try:
            entries = _entries(p)
        except (ValueError, OSError):
            continue
        for e in entries:
            if isinstance(e, dict) and e.get('name') == name and 'HX' in e:
                out = dict(e)
                out['_path'] = os.path.abspath(p)
                return out
    raise KeyError(name)


def multiplier_algebra(code):
    """Basis of {a : a o row(H_X) in row(H_X) and a o row(H_Z) in row(H_Z)} (o = componentwise).

    v is in row(H) iff N v = 0 for a basis N of ker(H) = row(H)^perp, so the condition on a is the linear
    system N diag(h) a = 0 for every row h of H_X (and the same for H_Z). By Randriambololona
    (Prop. 2.11, doc Lemma A) the code is non-factoring iff this algebra is span(1)."""
    HX, HZ, _, _ = arrays(code)
    blocks = []
    for H in (HX, HZ):
        N = nullspace3(H)
        for h in H:
            blocks.append((N * h[None, :]) % 3)
    M = np.vstack(blocks)
    return nullspace3(M)


def check_code(code):
    """Structural checks. Returns a dict of booleans and numbers (all must hold for a catalyst)."""
    HX, HZ, xL, zL = arrays(code)
    n = HX.shape[1]
    out = {}
    out['n'] = int(n)
    out['rX'], out['rZ'] = rank3(HX), rank3(HZ)
    out['full_rank_rows'] = bool(out['rX'] == HX.shape[0] and out['rZ'] == HZ.shape[0])
    out['commute'] = not ((HX @ HZ.T) % 3).any()
    out['k'] = int(n - out['rX'] - out['rZ'])
    out['xL_in_ker_HZ'] = not ((HZ @ xL) % 3).any()
    out['zL_in_ker_HX'] = not ((HX @ zL) % 3).any()
    out['xL_dot_zL'] = int(xL @ zL % 3)
    out['xL_nontrivial'] = not in_rowspace3(HX, xL)
    out['zL_nontrivial'] = not in_rowspace3(HZ, zL)
    A = multiplier_algebra(code)
    out['multiplier_algebra_dim'] = int(A.shape[0])
    ones = np.ones(n, dtype=np.int64)
    out['non_factoring'] = bool(A.shape[0] == 1 and in_rowspace3(A, ones))
    # C-hat^{(x) n}: (a, b) -> (-a, -b). It preserves row(H_X), row(H_Z) (closed under negation) and maps
    # x_L -> -x_L, z_L -> -z_L, so |j>_L = sum_{g in row H_X} |g + j x_L> -> |-j>_L with no phase.
    out['Chat_preserves_code'] = bool(in_rowspace3(HX, (-HX[0]) % 3) and in_rowspace3(HZ, (-HZ[0]) % 3))
    out['ok'] = bool(out['commute'] and out['k'] == 1 and out['xL_in_ker_HZ'] and out['zL_in_ker_HX']
                     and out['xL_dot_zL'] == 1 and out['xL_nontrivial'] and out['zL_nontrivial']
                     and out['non_factoring'] and out['full_rank_rows'])
    return out


# ---------------------------------------------------------------------------------- logical supports

def _has_logical(H, f, S):
    """Is there v supported on S with H v = 0 and f . v != 0?  <=>  f[S] not in row(H[:, S])."""
    if len(S) == 0:
        return False
    fS = f[S]
    if not fS.any():
        return False
    A = H[:, S]
    return rank3(np.vstack([A, fS.reshape(1, -1)])) > rank3(A)


def has_logical_support(code, positions, kind='any'):
    """kind 'X': S contains the support of a nontrivial X-type logical; 'Z' likewise; 'any': either
    (which also covers mixed logicals, see the module docstring)."""
    HX, HZ, xL, zL = arrays(code)
    S = sorted(set(int(p) for p in positions))
    if kind in ('X', 'any') and _has_logical(HZ, zL, S):
        return True
    if kind in ('Z', 'any') and _has_logical(HX, xL, S):
        return True
    return False


def contains_logical_support(code, positions):
    """True iff the set `positions` contains the support of a nontrivial logical operator of X type,
    Z type or mixed type (rank test, exact; see the module docstring)."""
    return has_logical_support(code, positions, 'any')


def _kernel_min_weight(H, f, chunk_dim=10):
    """Exhaustive enumeration of ker(H): minimum weight of v with f.v != 0 and all such vectors."""
    K = nullspace3(H)
    kd, n = K.shape
    best, vecs = None, []
    lo = kd - chunk_dim if kd > chunk_dim else 0
    Klo, Khi = K[:lo], K[lo:]
    hi = np.array(list(itertools.product(range(3), repeat=kd - lo)), dtype=np.int64)
    Vhi = (hi @ Khi) % 3 if kd - lo else np.zeros((1, n), dtype=np.int64)
    for c in itertools.product(range(3), repeat=lo):
        base = (np.array(c, dtype=np.int64) @ Klo) % 3 if lo else np.zeros(n, dtype=np.int64)
        V = (Vhi + base[None, :]) % 3
        ok = (V @ f) % 3 != 0
        if not ok.any():
            continue
        W = (V[ok] != 0).sum(axis=1)
        w = int(W.min())
        if best is None or w < best:
            best, vecs = w, [V[ok][W == w]]
        elif w == best:
            vecs.append(V[ok][W == w])
    allv = np.vstack(vecs) if vecs else np.zeros((0, n), dtype=np.int64)
    return best, allv


def _subset_min_weight(H, f, wmax):
    n = H.shape[1]
    for w in range(1, wmax + 1):
        sups = [S for S in itertools.combinations(range(n), w) if _has_logical(H, f, list(S))]
        if sups:
            vecs = []
            for S in sups:
                S = list(S)
                N = nullspace3(H[:, S])
                for c in itertools.product(range(3), repeat=N.shape[0]):
                    v = (np.array(c, dtype=np.int64) @ N) % 3
                    if (v != 0).all() and (v @ f[S]) % 3:
                        full = np.zeros(n, dtype=np.int64)
                        full[S] = v
                        vecs.append(full)
            return w, np.array(vecs, dtype=np.int64)
    return None, np.zeros((0, n), dtype=np.int64)


def min_weight_logicals(code, kind, method='auto', wmax=12):
    """Minimum weight of a nontrivial `kind` ('X' or 'Z') logical and all minimum-weight vectors.

    Returns dict(d, supports (sorted list of tuples), num_vectors, method). method 'kernel' enumerates
    ker H (3^dim vectors), 'subsets' tests every support of size w = 1, 2, ... with the rank test,
    'graph' (codes whose check columns have weight <= 2, such as surface codes) enumerates boundary to
    boundary paths, see qsurf.graph_min_weight_logicals."""
    HX, HZ, xL, zL = arrays(code)
    H, f = (HZ, zL) if kind == 'X' else (HX, xL)
    n = H.shape[1]
    kdim = n - rank3(H)
    if method == 'auto':
        method = 'kernel' if kdim <= 15 else 'subsets'
    if method == 'kernel':
        d, V = _kernel_min_weight(H, f)
    elif method == 'subsets':
        d, V = _subset_min_weight(H, f, wmax)
    else:
        raise ValueError(method)
    sups = sorted(set(tuple(int(i) for i in np.nonzero(v)[0]) for v in V))
    return dict(d=d, supports=sups, num_vectors=int(len(V)), method=method)


# ------------------------------------------------------------------------------------- 'seq:m' groups

def balanced_sizes(n, m):
    q, r = divmod(n, m)
    return [q + 1] * r + [q] * (m - r)


def groups_ok(code, groups):
    """(all groups pass, list of booleans) for the rule 'no group contains a logical support'."""
    flags = [not contains_logical_support(code, g) for g in groups]
    return all(flags), flags


def _structured_candidates(code, m):
    """Geometric colourings for codes with a 2D layout (qsurf): positions coloured by (a r + b c) mod m."""
    geo = code.get('geometry')
    if not geo or 'data_rc' not in geo:
        return []
    rc = geo['data_rc']
    cands = []
    for a in range(0, m):
        for b in range(0, m):
            if a == 0 and b == 0:
                continue
            g = [[] for _ in range(m)]
            for q, (r, c) in enumerate(rc):
                g[(a * r + b * c) % m].append(q)
            cands.append(g)
    return cands


def propose_groups(code, m, seed=0, max_iter=20000, restarts=50, balanced=True):
    """m groups of catalyst positions (a partition of 0..n-1) such that no group contains the support of
    a nontrivial logical operator, for the 'seq:m' control of protosim spec Sec. 7.2.

    m = 1 and m = 2 are impossible for every code with k >= 1: by the cleaning lemma, if a set A contains
    no logical support then its complement contains supports of both logical types.
    With balanced=True the group sizes differ by at most one (the layer then takes ceil(n/m) ticks).
    Order of preference: consecutive positions in code order if every group is smaller than
    min(d_X, d_Z) (always valid), then geometric colourings (qsurf), then a seeded local search.
    Each returned group is sorted. Raises RuntimeError if nothing is found."""
    n = int(code['n'])
    if m < 3:
        raise ValueError('m=%d: impossible, a partition into m <= 2 groups always has a group that '
                         'contains a logical support (cleaning lemma)' % m)
    if m > n:
        raise ValueError('m > n')
    sizes = balanced_sizes(n, m)
    dmin = min(int(code.get('dX', code['d'])), int(code.get('dZ', code['d'])))
    if max(sizes) < dmin:
        groups, s = [], 0
        for sz in sizes:
            groups.append(list(range(s, s + sz)))
            s += sz
        assert groups_ok(code, groups)[0]
        return groups
    for g in _structured_candidates(code, m):
        szs = sorted(len(x) for x in g)
        if balanced and szs[-1] - szs[0] > 1:
            continue
        if groups_ok(code, g)[0]:
            return [sorted(x) for x in g]
    rng = np.random.default_rng(seed)
    for rs in range(restarts):
        perm = list(rng.permutation(n))
        groups, s = [], 0
        for sz in sizes:
            groups.append(perm[s:s + sz])
            s += sz
        bad = [contains_logical_support(code, g) for g in groups]
        nbad = sum(bad)
        for it in range(max_iter):
            if nbad == 0:
                return [sorted(int(x) for x in g) for g in groups]
            gi = int(rng.choice([i for i in range(m) if bad[i]]))
            gj = int(rng.choice([j for j in range(m) if j != gi]))
            xi = int(rng.integers(len(groups[gi])))
            xj = int(rng.integers(len(groups[gj])))
            groups[gi][xi], groups[gj][xj] = groups[gj][xj], groups[gi][xi]
            bi = contains_logical_support(code, groups[gi])
            bj = contains_logical_support(code, groups[gj])
            new = nbad - bad[gi] - bad[gj] + bi + bj
            if new <= nbad or rng.random() < 0.02:
                bad[gi], bad[gj], nbad = bi, bj, new
            else:
                groups[gi][xi], groups[gj][xj] = groups[gj][xj], groups[gi][xi]
    raise RuntimeError('no valid partition found for m=%d' % m)
