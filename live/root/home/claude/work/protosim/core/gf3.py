"""Small dense linear algebra over GF(3) (and GF(2)) with numpy, used by the IR checks and the tests."""
import numpy as np

INV3 = np.array([0, 1, 2])  # 1^-1 = 1, 2^-1 = 2


def rref(A, mod=3):
    """Reduced row echelon form mod 2 or 3. Returns (R, pivots)."""
    R = np.array(A, dtype=np.int64) % mod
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
        if mod == 3:
            R[r] = (R[r] * INV3[R[r, c]]) % 3
        col = R[:, c].copy()
        col[r] = 0
        nzr = np.nonzero(col)[0]
        if len(nzr):
            R[nzr] = (R[nzr] - np.outer(col[nzr], R[r])) % mod
        piv.append(c)
        r += 1
    return R, piv


def rank(A, mod=3):
    A = np.atleast_2d(np.array(A, dtype=np.int64))
    if A.size == 0:
        return 0
    return len(rref(A, mod)[1])


def nullspace(A, n=None, mod=3):
    """Basis (rows) of {x : A x = 0}."""
    A = np.atleast_2d(np.array(A, dtype=np.int64)) % mod
    if A.size == 0:
        assert n is not None
        return np.eye(n, dtype=np.int64)
    m, n = A.shape
    R, piv = rref(A, mod)
    free = [c for c in range(n) if c not in piv]
    N = np.zeros((len(free), n), dtype=np.int64)
    for k, f in enumerate(free):
        N[k, f] = 1
        for i, p in enumerate(piv):
            N[k, p] = (-R[i, f]) % mod
    return N


def in_rowspace(A, v, mod=3):
    A = np.atleast_2d(np.array(A, dtype=np.int64))
    v = np.array(v, dtype=np.int64) % mod
    if A.size == 0:
        return not v.any()
    return rank(np.vstack([A, v]), mod) == rank(A, mod)


def solve_left(A, v, mod=3):
    """Find c with c A = v (mod), or None."""
    A = np.atleast_2d(np.array(A, dtype=np.int64)) % mod
    m, n = A.shape
    aug = np.hstack([A.T, np.array(v, dtype=np.int64).reshape(-1, 1) % mod])
    R, piv = rref(aug, mod)
    if m in piv:
        return None
    c = np.zeros(m, dtype=np.int64)
    for i, p in enumerate(piv):
        c[p] = R[i, m]
    return c
