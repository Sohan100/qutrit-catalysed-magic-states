"""Local search for a small Z_iZ_j verification set (relaxed or standard condition, see ilp_cat2.py)."""
import sys, numpy as np, itertools
sys.path.insert(0, '.')
import ilp_cat2 as L

def run(N, t, mode, src, s=0, m=6, iters=4000, restarts=8, seed=1):
    X, K = L.patterns(N, t)
    R = L.requirements(X, K, N, t, mode, src, s)
    keep = R > 0
    X, K, R = X[keep], K[keep], R[keep].astype(np.int16)
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    A = L.detect_matrix(X, pairs)
    rng = np.random.default_rng(seed)
    best_all = None
    for rs in range(restarts):
        sel = list(rng.choice(len(pairs), m, replace=False))
        cnt = A[:, sel].sum(axis=1, dtype=np.int16)
        cur = np.maximum(R - cnt, 0).sum()
        T = 2.0
        for it in range(iters):
            pos = rng.integers(m); new = rng.integers(len(pairs))
            if new in sel:
                continue
            cnt2 = cnt - A[:, sel[pos]].astype(np.int16) + A[:, new]
            val = np.maximum(R - cnt2, 0).sum()
            if val <= cur or rng.random() < np.exp((cur - val) / T):
                sel[pos] = new; cnt = cnt2; cur = val
            T = max(0.05, T * 0.999)
            if cur == 0:
                break
        print('restart %d: deficit %d, %s' % (rs, cur, sorted(pairs[i] for i in sel)), flush=True)
        if cur == 0:
            return sorted(pairs[i] for i in sel)
    return None

if __name__ == '__main__':
    N = int(sys.argv[1]); t = int(sys.argv[2]); mode = sys.argv[3]
    src = [int(v) for v in sys.argv[4].split(',')] if sys.argv[4] != '-' else None
    m = int(sys.argv[5]); s = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    print('RESULT', run(N, t, mode, src, s, m))
