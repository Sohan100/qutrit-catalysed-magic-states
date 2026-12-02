"""Bivariate bicycle codes of Bravyi et al., arXiv:2308.07915.

Qubit indexing used everywhere in studies/BB/baseline:
  data qubit q in [0, n).  Left block L: q = a*m + b  <->  monomial x^a y^b.
                           Right block R: q = n/2 + a*m + b.
  x = S_l (x) I_m, y = I_l (x) S_m with (S_k)_{i,j} = 1 iff j = i+1 mod k.
  H_X = [A | B],  H_Z = [B^T | A^T],  A = A1 + A2 + A3,  B = B1 + B2 + B3 (terms in the order listed below,
  which is the order the depth-7 schedule of the paper uses).

Run as a script to build the three codes, check n, k, H_X H_Z^T = 0, search for minimum-weight logicals and
write logicals_<n>.json:   python bbcodes.py [72 90 144]
"""
import sys
sys.dont_write_bytecode = True
import json
import os
import time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))

# (a, b) = exponents of x and y.  Order of terms = A1, A2, A3 / B1, B2, B3.
CODES = {
    72: dict(l=6, m=6, A=[(3, 0), (0, 1), (0, 2)], B=[(0, 3), (1, 0), (2, 0)], d=6, k=12),
    90: dict(l=15, m=3, A=[(9, 0), (0, 1), (0, 2)], B=[(0, 0), (2, 0), (7, 0)], d=10, k=8),
    144: dict(l=12, m=6, A=[(3, 0), (0, 1), (0, 2)], B=[(0, 3), (1, 0), (2, 0)], d=12, k=12),
}


def mono(l, m, a, b):
    """Matrix of x^a y^b, shape (lm, lm)."""
    Sl = np.roll(np.eye(l, dtype=np.uint8), 1, axis=1)
    Sm = np.roll(np.eye(m, dtype=np.uint8), 1, axis=1)
    return np.kron(np.linalg.matrix_power(Sl, a) % 2, np.linalg.matrix_power(Sm, b) % 2).astype(np.uint8)


def poly_str(terms):
    out = []
    for a, b in terms:
        s = ''
        if a:
            s += 'x' + ('^%d' % a if a > 1 else '')
        if b:
            s += 'y' + ('^%d' % b if b > 1 else '')
        out.append(s or '1')
    return ' + '.join(out)


class BBCode:
    def __init__(self, n):
        spec = CODES[n]
        self.n = n
        self.l, self.m = spec['l'], spec['m']
        self.h = self.l * self.m
        assert 2 * self.h == n
        self.d_paper = spec['d']
        self.k_paper = spec['k']
        self.Aterms, self.Bterms = spec['A'], spec['B']
        self.A_t = [mono(self.l, self.m, a, b) for a, b in self.Aterms]
        self.B_t = [mono(self.l, self.m, a, b) for a, b in self.Bterms]
        A = sum(self.A_t) % 2
        B = sum(self.B_t) % 2
        self.A, self.B = A.astype(np.uint8), B.astype(np.uint8)
        self.HX = np.hstack([A, B]).astype(np.uint8)
        self.HZ = np.hstack([B.T, A.T]).astype(np.uint8)

    # neighbours in the order used by the schedule (paper's decoder_setup convention):
    #   X check i: 0,1,2 -> L via A1,A2,A3 rows; 3,4,5 -> R via B1,B2,B3 rows
    #   Z check i: 0,1,2 -> L via B1,B2,B3 columns (B^T); 3,4,5 -> R via A1,A2,A3 columns (A^T)
    def x_nbr(self, i, t):
        if t < 3:
            return int(np.flatnonzero(self.A_t[t][i])[0])
        return self.h + int(np.flatnonzero(self.B_t[t - 3][i])[0])

    def z_nbr(self, i, t):
        if t < 3:
            return int(np.flatnonzero(self.B_t[t][:, i])[0])
        return self.h + int(np.flatnonzero(self.A_t[t - 3][:, i])[0])

    def translate(self, v, a, b):
        """Apply the code automorphism x^a y^b (same shift on both blocks) to a length-n vector."""
        l, m, h = self.l, self.m, self.h
        idx = np.arange(h)
        i, j = idx // m, idx % m
        new = ((i + a) % l) * m + (j + b) % m
        out = np.zeros_like(v)
        out[new] = v[idx]
        out[h + new] = v[h + idx]
        return out


# ------------------------------------------------------------------ GF(2) linear algebra
def rref(M):
    """Row-reduce a copy of M over GF(2). Returns (R, pivots)."""
    R = (np.array(M, dtype=np.uint8) % 2).copy()
    rows, cols = R.shape
    piv = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        nz = np.flatnonzero(R[r:, c])
        if len(nz) == 0:
            continue
        p = r + nz[0]
        if p != r:
            R[[r, p]] = R[[p, r]]
        others = np.flatnonzero(R[:, c])
        others = others[others != r]
        if len(others):
            R[others] ^= R[r]
        piv.append(c)
        r += 1
    return R[:r], piv


def rank(M):
    return len(rref(M)[1])


def nullspace(M):
    """Basis of {v : M v = 0} as rows."""
    M = np.array(M, dtype=np.uint8) % 2
    n = M.shape[1]
    R, piv = rref(M)
    free = [c for c in range(n) if c not in set(piv)]
    out = []
    for f in free:
        v = np.zeros(n, dtype=np.uint8)
        v[f] = 1
        for i, pc in enumerate(piv):
            if R[i, f]:
                v[pc] = 1
        out.append(v)
    return np.array(out, dtype=np.uint8).reshape(len(out), n)


def in_rowspace(M, v):
    return rank(np.vstack([M, v])) == rank(M)


def logical_basis(HX, HZ):
    """Symplectic basis (LX, LZ), k x n each, with LX LZ^T = I, LX in ker HZ, LZ in ker HX."""
    n = HX.shape[1]
    k = n - rank(HX) - rank(HZ)
    # Z logicals: ker HX modulo rowspace HZ
    def complement(ker, stab):
        basis = []
        cur = stab.copy()
        r0 = rank(cur)
        for v in ker:
            t = np.vstack([cur, v])
            if rank(t) > r0:
                cur = t
                r0 += 1
                basis.append(v)
        return np.array(basis, dtype=np.uint8)
    LZ = complement(nullspace(HX), HZ)
    LX = complement(nullspace(HZ), HX)
    assert len(LZ) == k and len(LX) == k
    # symplectic Gram-Schmidt: make LX LZ^T = I
    LX, LZ = LX.copy(), LZ.copy()
    G = (LX.astype(int) @ LZ.T.astype(int)) % 2
    # solve: replace LX by T LX with T G = I  ->  T = G^{-1}
    Ginv = gf2_inv(G)
    LX = (Ginv.astype(int) @ LX.astype(int)) % 2
    assert np.array_equal((LX.astype(int) @ LZ.T.astype(int)) % 2, np.eye(k, dtype=int))
    return LX.astype(np.uint8), LZ.astype(np.uint8)


def gf2_inv(G):
    k = G.shape[0]
    aug = np.hstack([G % 2, np.eye(k, dtype=np.uint8)]).astype(np.uint8)
    R, piv = rref(aug)
    assert piv[:k] == list(range(k)), 'singular'
    return R[:, k:]


# ------------------------------------------------------------------ low-weight logical search
def min_weight_solutions(H, row, trials=200, seed=0, osd_order=10, max_iter=50):
    """Find low-weight e with H e = 0 and row . e = 1 by BP+OSD-CS on [H; row] with random priors.
    Returns a dict weight -> set of tuples (supports)."""
    from ldpc import BpOsdDecoder
    rng = np.random.default_rng(seed)
    M = np.vstack([H, row]).astype(np.uint8)
    syn = np.zeros(M.shape[0], dtype=np.uint8)
    syn[-1] = 1
    found = {}
    for t in range(trials):
        pri = rng.uniform(0.01, 0.2, size=M.shape[1])
        dec = BpOsdDecoder(M, error_channel=list(pri), max_iter=max_iter, bp_method='minimum_sum',
                           ms_scaling_factor=0.9, osd_method='osd_cs', osd_order=osd_order)
        e = dec.decode(syn).astype(np.uint8)
        assert not ((M.astype(int) @ e) % 2 != syn).any()
        w = int(e.sum())
        found.setdefault(w, set()).add(tuple(np.flatnonzero(e).tolist()))
    return found


def class_of(v, Ldual):
    return tuple(((Ldual.astype(int) @ v.astype(int)) % 2).tolist())


def search_logicals(code, trials=60, seed=1, osd_order=10):
    """Collect minimum-weight Z and X logicals.  Uses BP+OSD on [H_X; x_j] (Z side) and [H_Z; z_j] (X side) for
    every basis partner j, then closes the found sets under the l*m translations."""
    HX, HZ = code.HX, code.HZ
    LX, LZ = logical_basis(HX, HZ)
    k = LX.shape[0]
    res = {}
    for side, H, partners in (('Z', HX, LX), ('X', HZ, LZ)):
        allw = {}
        for j in range(k):
            f = min_weight_solutions(H, partners[j], trials=trials, seed=seed + 1000 * j, osd_order=osd_order)
            for w, s in f.items():
                allw.setdefault(w, set()).update(s)
        wmin = min(allw)
        base = allw[wmin]
        # close under translations
        orb = set()
        for sup in base:
            v = np.zeros(code.n, dtype=np.uint8)
            v[list(sup)] = 1
            for a in range(code.l):
                for b in range(code.m):
                    u = code.translate(v, a, b)
                    orb.add(tuple(np.flatnonzero(u).tolist()))
        res[side] = dict(wmin=wmin, found=sorted(base), orbit=sorted(orb),
                         hist={int(w): len(s) for w, s in sorted(allw.items())})
    return LX, LZ, res


def pick_symplectic(code, LX, LZ, zsups, xsups, tries=20000, seed=0):
    """Pick k Z logicals from zsups (independent classes) and k X logicals from xsups with Z_i . X_j = delta_ij.
    Returns (zsel, xsel) lists of supports, or the best partial result (zsel complete, xsel None where the dual
    class has no weight-d representative)."""
    rng = np.random.default_rng(seed)
    n, k = code.n, LX.shape[0]
    def vec(s):
        v = np.zeros(n, dtype=np.uint8)
        v[list(s)] = 1
        return v
    zcls = {}
    for s in zsups:
        zcls.setdefault(class_of(vec(s), LX), s)    # Z logical class: its commutation with the X basis
    xcls = {}
    for s in xsups:
        xcls.setdefault(class_of(vec(s), LZ), s)
    zc = [np.array(c, dtype=np.uint8) for c in zcls]
    best = None
    for t in range(tries):
        order = rng.permutation(len(zc))
        chosen = []
        for i in order:
            cand = chosen + [zc[i]]
            if rank(np.array(cand)) == len(cand):
                chosen = cand
            if len(chosen) == k:
                break
        Bm = np.array(chosen, dtype=np.uint8)   # rows b_j: Z_j = sum_i b_ji Zbasis_i ; commutation a.b
        # need a_i with a_i . b_j = delta_ij  ->  A = (Bm^{-1})^T
        Am = gf2_inv(Bm).T % 2
        got = [tuple(int(x) for x in a) in xcls for a in Am]
        score = sum(got)
        if best is None or score > best[0]:
            best = (score, [zcls[tuple(int(x) for x in b)] for b in Bm],
                    [xcls.get(tuple(int(x) for x in a)) for a in Am], Am)
        if score == k:
            break
    return best


def check_pair_set(code, zsel, xsel):
    n = code.n
    def vec(s):
        v = np.zeros(n, dtype=np.uint8)
        v[list(s)] = 1
        return v
    Z = np.array([vec(s) for s in zsel])
    X = np.array([vec(s) for s in xsel])
    assert not ((code.HX.astype(int) @ Z.T) % 2).any(), 'Z not in ker HX'
    assert not ((code.HZ.astype(int) @ X.T) % 2).any(), 'X not in ker HZ'
    G = (X.astype(int) @ Z.T.astype(int)) % 2
    return G


def build_and_check(n, trials=60, osd_order=10):
    t0 = time.time()
    code = BBCode(n)
    HX, HZ = code.HX, code.HZ
    comm = (HX.astype(int) @ HZ.T.astype(int)) % 2
    assert not comm.any()
    rx, rz = rank(HX), rank(HZ)
    k = n - rx - rz
    assert (HX.sum(1) == 6).all() and (HZ.sum(1) == 6).all() and (HX.sum(0) == 3).all() and (HZ.sum(0) == 3).all()
    LX, LZ, res = search_logicals(code, trials=trials, osd_order=osd_order)
    zs, xs = res['Z']['orbit'], res['X']['orbit']
    best = pick_symplectic(code, LX, LZ, zs, xs)
    score, zsel, xsel, Am = best
    # put pairs whose X partner already has minimum weight first, so logical 0 has |Z|=|X|=min if possible
    order = sorted(range(len(zsel)), key=lambda i: xsel[i] is None)
    zsel = [zsel[i] for i in order]
    xsel = [xsel[i] for i in order]
    # missing partners: minimum-weight X in the coset fixed by commutation with all chosen Z (BP+OSD search)
    Zm = np.array([np.isin(np.arange(code.n), s).astype(np.uint8) for s in zsel])
    filled = []
    for i, s in enumerate(xsel):
        if s is None:
            xsel[i] = coset_min(np.vstack([HZ, Zm]), HZ.shape[0] + i, trials=4 * trials, osd_order=osd_order)
            filled.append(i)
    G = check_pair_set(code, zsel, xsel)
    out = dict(
        n=n, k=int(k), d_paper=code.d_paper, l=code.l, m=code.m,
        A=poly_str(code.Aterms), B=poly_str(code.Bterms), A_terms=code.Aterms, B_terms=code.Bterms,
        rank_HX=int(rx), rank_HZ=int(rz),
        indexing='data q: L block q=a*m+b for x^a y^b, R block q=n/2+a*m+b; HX=[A|B], HZ=[B^T|A^T]',
        HX=HX.astype(int).tolist(), HZ=HZ.astype(int).tolist(),
        z_min_weight=res['Z']['wmin'], x_min_weight=res['X']['wmin'],
        z_weight_hist_bposd=res['Z']['hist'], x_weight_hist_bposd=res['X']['hist'],
        n_z_min_found=len(res['Z']['orbit']), n_x_min_found=len(res['X']['orbit']),
        zbar=[list(s) for s in zsel], xbar=[list(s) for s in xsel],
        zbar_weights=[len(s) for s in zsel], xbar_weights=[len(s) for s in xsel],
        x_partners_not_min_weight=filled,
        pairing_matrix_is_identity=bool(np.array_equal(G, np.eye(k, dtype=int))),
        note=('zbar[j], xbar[j] form a symplectic basis: xbar[i] . zbar[j] = delta_ij. zbar[0], xbar[0] is the '
              'pair for logical 0. z_min_all lists every minimum-weight Z logical found (BP+OSD search closed '
              'under the l*m translations).'),
        z_min_all=[list(s) for s in zs],
        x_min_all=[list(s) for s in xs],
        seconds=time.time() - t0,
    )
    return code, out


def coset_min(M, onerow, trials=200, seed=7, osd_order=10, max_iter=50):
    """Minimum-weight e (BP+OSD, random priors) with M e = unit vector at row ``onerow``."""
    from ldpc import BpOsdDecoder
    rng = np.random.default_rng(seed)
    syn = np.zeros(M.shape[0], dtype=np.uint8)
    syn[onerow] = 1
    best = None
    for t in range(trials):
        pri = rng.uniform(0.01, 0.2, size=M.shape[1])
        dec = BpOsdDecoder(M.astype(np.uint8), error_channel=list(pri), max_iter=max_iter,
                           bp_method='minimum_sum', ms_scaling_factor=0.9, osd_method='osd_cs', osd_order=osd_order)
        e = dec.decode(syn).astype(np.uint8)
        assert not (((M.astype(int) @ e) % 2) != syn).any()
        if best is None or e.sum() < best.sum():
            best = e
    return tuple(np.flatnonzero(best).tolist())


def greedy_reduce(v, S, passes=20):
    """Lower the weight of v by adding rows of S (same-type stabilizers) while it helps."""
    v = v.copy()
    for _ in range(passes):
        improved = False
        for r in S:
            u = v ^ r
            if u.sum() < v.sum():
                v = u
                improved = True
        if not improved:
            break
    return v


if __name__ == '__main__':
    ns = [int(a) for a in sys.argv[1:]] or [72, 90, 144]
    for n in ns:
        code, out = build_and_check(n)
        path = os.path.join(HERE, 'logicals_%d.json' % n)
        with open(path, 'w') as f:
            json.dump(out, f)
        print('[[%d,%d]] rankHX=%d rankHZ=%d  min|Z|=%d (%d found)  min|X|=%d (%d found)  zbar w=%s  xbar w=%s  '
              'identity=%s  missing-x=%s  (%.0fs)' % (
                  n, out['k'], out['rank_HX'], out['rank_HZ'], out['z_min_weight'], out['n_z_min_found'],
                  out['x_min_weight'], out['n_x_min_found'], out['zbar_weights'], out['xbar_weights'],
                  out['pairing_matrix_is_identity'], out['x_partners_not_min_weight'], out['seconds']),
              flush=True)
        print('   BP+OSD weight histograms Z %s X %s' % (out['z_weight_hist_bposd'], out['x_weight_hist_bposd']))
