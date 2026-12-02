"""Search for a symplectic basis made only of minimum-weight logicals (randomized greedy with restarts).

  python pairs.py 144 [restarts]
Reads logicals_<n>.json (z_min_all, x_min_all, current basis zbar/xbar).  Each logical's class is its commutation
pattern with the current basis.  We pick pairs (a_i, b_i) of X and Z classes step by step with a_i . b_j = delta_ij.
Pair 0 is kept fixed (it must already be minimum weight on both sides). If a full basis of
minimum-weight pairs is found, zbar/xbar are replaced (old ones kept as zbar_prev/xbar_prev).
"""
import sys
sys.dont_write_bytecode = True
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def main(n, restarts=3000, seed=0):
    path = os.path.join(HERE, 'logicals_%d.json' % n)
    d = json.load(open(path))
    N, k = d['n'], d['k']
    def vec(s):
        v = np.zeros(N, dtype=np.int64)
        v[list(s)] = 1
        return v
    Zb = np.array([vec(s) for s in d['zbar']])
    Xb = np.array([vec(s) for s in d['xbar']])
    assert np.array_equal((Xb @ Zb.T) % 2, np.eye(k, dtype=np.int64))
    pw = 1 << np.arange(k)
    zcls, xcls = {}, {}
    for s in d['z_min_all']:
        zcls.setdefault(int(((Xb @ vec(s)) % 2) @ pw), s)
    for s in d['x_min_all']:
        xcls.setdefault(int(((Zb @ vec(s)) % 2) @ pw), s)
    zcls[1], xcls[1] = d['zbar'][0], d['xbar'][0]     # logical 0 keeps its exact supports
    ZC = np.array(sorted(zcls), dtype=np.int64)
    XC = np.array(sorted(xcls), dtype=np.int64)
    par = np.array([bin(i).count('1') & 1 for i in range(1 << k)], dtype=np.int8)
    print('distinct minimum-weight classes: Z %d, X %d' % (len(ZC), len(XC)), flush=True)
    rng = np.random.default_rng(seed)
    best = []
    for rs in range(restarts):
        A, B = [1], [1]          # keep logical 0 (class e_0 on both sides) as it is
        for step in range(1, k):
            mx = np.ones(len(XC), dtype=bool)
            for b in B:
                mx &= par[XC & b] == 0
            for a in A:
                mx &= XC != a
            cand = XC[mx]
            rng.shuffle(cand)
            ok = False
            for a in cand[:40]:
                mz = par[ZC & a] == 1
                for a2 in A:
                    mz &= par[ZC & a2] == 0
                zs = ZC[mz]
                if len(zs):
                    A.append(int(a))
                    B.append(int(rng.choice(zs)))
                    ok = True
                    break
            if not ok:
                break
        if len(A) > len(best):
            best = list(zip(A, B))
        if len(best) == k:
            break
    print('largest all-minimum-weight symplectic set: %d of %d pairs (restart %d)' % (len(best), k, rs), flush=True)
    if len(best) == k:
        zsel = [zcls[b] for _, b in best]
        xsel = [xcls[a] for a, _ in best]
        Z = np.array([vec(s) for s in zsel])
        X = np.array([vec(s) for s in xsel])
        assert np.array_equal((X @ Z.T) % 2, np.eye(k, dtype=np.int64))
        Hx, Hz = np.array(d['HX']), np.array(d['HZ'])
        assert not ((Hx @ Z.T) % 2).any() and not ((Hz @ X.T) % 2).any()
        d['zbar_prev'], d['xbar_prev'] = d['zbar'], d['xbar']
        d['zbar'], d['xbar'] = zsel, xsel
        d['zbar_weights'] = [len(s) for s in zsel]
        d['xbar_weights'] = [len(s) for s in xsel]
        d['x_partners_not_min_weight'] = []
        d['pairing_matrix_is_identity'] = True
        d['note'] = d['note'] + ' Basis replaced by pairs.py: every zbar[j] and xbar[j] has minimum weight.'
        json.dump(d, open(path, 'w'))
        print('wrote new basis: zbar w %s xbar w %s' % (d['zbar_weights'], d['xbar_weights']), flush=True)


if __name__ == '__main__':
    main(int(sys.argv[1]), int(sys.argv[2]) if len(sys.argv) > 2 else 3000)
