"""Minimum Z_iZ_j verification set for a line-prepared cat, by ILP with lazy constraint generation (see ilp_cat.py
for the model).  Memory-light: patterns are int64 bit masks, the ILP only holds violated constraints."""
import itertools, sys, numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csr_matrix

def cost_of(C):
    n = len(C); pairs = 0; i = 0
    while i < n - 1:
        if C[i + 1] == C[i] + 1:
            pairs += 1; i += 2
        else:
            i += 1
    return n - pairs

def patterns(N, t):
    out = {}
    for size in range(1, 2 * t + 1):
        for C in itertools.combinations(range(1, N), size):
            k = cost_of(C)
            if k > t:
                continue
            x = 0; cur = 0; ci = 0
            for i in range(N):
                if ci < len(C) and C[ci] == i:
                    cur ^= 1; ci += 1
                if cur:
                    x |= 1 << i
            if x not in out or out[x] > k:
                out[x] = k
    X = np.array(list(out.keys()), dtype=np.int64); K = np.array(list(out.values()), dtype=np.int64)
    return X, K

def popcount(X):
    c = np.zeros_like(X)
    for i in range(40):
        c += (X >> i) & 1
    return c

def requirements(X, K, N, t, mode, src=None, s=0, D=None):
    """Masking checks a pattern needs.  mode 'std': weight <= k.  mode 'rel': hand-off condition for a protocol
    fault distance D (default t + 1) with nS = len(src) source qubits (nS = |Zbar_src| = d_src) and 15 target qubits,
    in the representative with b <= 7, safe for any number of cats (catglobal.py):
        a <= k + floor(k (nS - D) / (D - 1))   and   b <= k + floor(k (8 - D) / (D - 1)).
    A pattern made with K faults and seen by c checks passes with K + c faults, so it needs the smallest c with
    both bounds at K + c (at most D - K)."""
    w = popcount(X)
    if mode == 'std':
        w = np.minimum(w, N - w)
        return np.maximum(0, np.minimum(w, t + 1) - K)
    D = t + 1 if D is None else D
    sm = 0
    for i in src:
        sm |= 1 << i
    nS = len(src); nT = N - nS
    a = popcount(X & sm); b = w - a
    flip = b > nT // 2
    a = np.where(flip, nS - a, a); b = np.where(flip, nT - b, b)
    need = np.full(len(X), -1, dtype=np.int64)
    for c in range(0, D + 1):
        k = K + c
        la = k + (k * (nS - D)) // (D - 1); lb = k + (k * (8 - D)) // (D - 1)
        okc = (a <= la) & (b <= lb) & (need < 0)
        need[okc] = c
    need[need < 0] = D
    return np.minimum(need, np.maximum(D - K, 0))


def detect_matrix(X, pairs):
    A = np.zeros((len(X), len(pairs)), dtype=np.int8)
    for pi, (i, j) in enumerate(pairs):
        A[:, pi] = ((X >> i) ^ (X >> j)) & 1
    return A

def solve(N, t, mode="std", src=None, s=0, allowed=None, time_limit=90, verbose=True):
    X, K = patterns(N, t)
    R = requirements(X, K, N, t, mode, src, s)
    keep = R > 0
    X, K, R = X[keep], K[keep], R[keep]
    pairs = allowed or [(i, j) for i in range(N) for j in range(i + 1, N)]
    # start with the patterns of lowest cost
    active = np.flatnonzero(K <= 1)
    it = 0
    while True:
        it += 1
        A = detect_matrix(X[active], pairs)
        # dedupe identical rows keeping max requirement
        key = {}
        for r, row in enumerate(A):
            kb = row.tobytes()
            if kb not in key or R[active[r]] > R[active[key[kb]]]:
                key[kb] = r
        rows = sorted(key.values())
        A2 = csr_matrix(A[rows]); b2 = R[active[rows]].astype(float)
        res = milp(np.ones(len(pairs)), constraints=[LinearConstraint(A2, lb=b2, ub=np.inf)],
                   integrality=np.ones(len(pairs)), bounds=Bounds(0, 1),
                   options=dict(time_limit=time_limit, disp=False))
        if res.x is None:
            print('infeasible/timeout', res.message); return None
        sel = [pairs[i] for i in range(len(pairs)) if res.x[i] > 0.5]
        m = np.zeros(len(X), dtype=np.int64)
        for (i, j) in sel:
            m += ((X >> i) ^ (X >> j)) & 1
        viol = np.flatnonzero(m < R)
        if verbose:
            print('iter %d: %d active rows (%d unique), %d checks, violations %d, %s' % (
                it, len(active), len(rows), len(sel), len(viol), res.message[:40]), flush=True)
        if len(viol) == 0:
            return sel
        # add the most violated (up to 3000)
        order = viol[np.argsort(-(R[viol] - m[viol]))][:3000]
        active = np.union1d(active, order)

if __name__ == '__main__':
    N = int(sys.argv[1]); t = int(sys.argv[2]); mode = sys.argv[3]
    src = [int(v) for v in sys.argv[4].split(',')] if mode == 'rel' else None
    s = int(sys.argv[5]) if len(sys.argv) > 5 else 0
    sel = solve(N, t, mode, src, s)
    print('RESULT', len(sel) if sel else None, sel)
