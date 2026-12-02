"""Local search for a verification set whose checks form a matching (no cat qubit in two checks), relaxed
condition, static cut model with singleton discount (exact for matchings, see hcat.py)."""
import sys, numpy as np
sys.path.insert(0, '.')
import ilp_cat2 as L

def run(N, t, src, m, iters=6000, restarts=10, seed=1, s=0, D=None):
    X, K = L.patterns(N, t)
    R = L.requirements(X, K, N, t, 'rel', src, s, D)
    keep = R > 0
    X, K, R = X[keep], K[keep], R[keep].astype(np.int16)
    pairs = [(i, j) for i in range(N) for j in range(i + 1, N)]
    A = L.detect_matrix(X, pairs)
    rng = np.random.default_rng(seed)
    def valid(sel):
        q = [x for p in sel for x in pairs[p]]
        return len(q) == len(set(q))
    for rs in range(restarts):
        while True:
            sel = list(rng.choice(len(pairs), m, replace=False))
            if valid(sel):
                break
        cnt = A[:, sel].sum(axis=1, dtype=np.int16)
        cur = np.maximum(R - cnt, 0).sum()
        T = 2.0
        for it in range(iters):
            pos = rng.integers(m); new = int(rng.integers(len(pairs)))
            if new in sel:
                continue
            trial = sel.copy(); trial[pos] = new
            if not valid(trial):
                continue
            cnt2 = cnt - A[:, sel[pos]].astype(np.int16) + A[:, new]
            val = np.maximum(R - cnt2, 0).sum()
            if val <= cur or rng.random() < np.exp((cur - val) / T):
                sel = trial; cnt = cnt2; cur = val
            T = max(0.05, T * 0.999)
            if cur == 0:
                break
        print('restart %d: deficit %d, %s' % (rs, cur, sorted(pairs[i] for i in sel)), flush=True)
        if cur == 0:
            return sorted(pairs[i] for i in sel)
    return None

if __name__ == '__main__':
    N = int(sys.argv[1]); t = int(sys.argv[2]); src = [int(v) for v in sys.argv[3].split(',')]; m = int(sys.argv[4])
    print('RESULT', m, run(N, t, src, m, D=t + 1))
