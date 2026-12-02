"""Circuit distance of the Z-memory circuits (X-type faults that flip a Z logical without a Z detection event).

  python circuit_distance.py <n> <rounds> [--milp SECONDS] [--trials T] [--stim] [--noise SD6]

1. BP+OSD-CS (order 10, random priors) on [H; L_j] e = [0; 1] for every observable j: an upper bound.
2. MILP (scipy HiGHS): minimize |e| s.t. H e = 0 mod 2, L_j e = 1 mod 2, per j, with a time limit.  If HiGHS
   proves optimality for every j this is the exact circuit distance of the DEM (each DEM column = one fault
   mechanism class, stim merges faults with identical symptoms).
3. stim's search_for_undetectable_logical_errors with bounded search sizes (another upper bound).
shortest_graphlike_error needs a graph-like DEM, which BB circuits do not have, so we do not use it.
"""
import sys
sys.dont_write_bytecode = True
import argparse
import json
import os
import time
import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import run_mem as R  # noqa: E402
import noise as N  # noqa: E402


def bposd_search(H, L, trials=100, seed=0, order=10):
    from ldpc import BpOsdDecoder
    rng = np.random.default_rng(seed)
    best = (10 ** 9, None, None)
    for j in range(L.shape[0]):
        M = sp.vstack([H, L[j]]).tocsc().astype(np.uint8)
        syn = np.zeros(M.shape[0], dtype=np.uint8)
        syn[-1] = 1
        for t in range(trials):
            pri = rng.uniform(0.001, 0.1, size=M.shape[1])
            dec = BpOsdDecoder(M, error_channel=list(pri), max_iter=30, bp_method='minimum_sum',
                               ms_scaling_factor=0.9, osd_method='osd_cs', osd_order=order)
            e = dec.decode(syn)
            assert (((M @ e) % 2) == syn).all()
            w = int(e.sum())
            if w < best[0]:
                best = (w, j, np.flatnonzero(e).tolist())
    return best


def milp(H, L, j, time_limit=300.0):
    from scipy.optimize import milp as _milp, LinearConstraint, Bounds
    H = H.tocsr().astype(np.int64)
    nd, ne = H.shape
    deg = np.asarray(H.sum(axis=1)).ravel()
    lj = L[j].toarray().ravel().astype(np.int64)
    # variables: e (ne binary), s (nd integer), t (1 integer)
    A1 = sp.hstack([H, -2 * sp.identity(nd, format='csr', dtype=np.int64), sp.csr_matrix((nd, 1), dtype=np.int64)])
    A2 = sp.hstack([sp.csr_matrix(lj.reshape(1, -1)), sp.csr_matrix((1, nd), dtype=np.int64),
                    sp.csr_matrix(np.array([[-2]]))])
    A = sp.vstack([A1, A2]).tocsr().astype(float)
    lb = np.concatenate([np.zeros(nd), [1]])
    ub = lb.copy()
    c = np.concatenate([np.ones(ne), np.zeros(nd + 1)])
    integ = np.ones(ne + nd + 1)
    lo = np.zeros(ne + nd + 1)
    hi = np.concatenate([np.ones(ne), np.floor(deg / 2), [lj.sum() // 2 + 1]])
    t0 = time.time()
    res = _milp(c, constraints=LinearConstraint(A, lb, ub), integrality=integ, bounds=Bounds(lo, hi),
                options=dict(time_limit=time_limit, disp=False))
    dt = time.time() - t0
    w = None if res.x is None else int(round(res.x[:ne].sum()))
    bound = getattr(res, 'mip_dual_bound', None)
    return dict(j=j, status=int(res.status), message=str(res.message), weight=w, dual_bound=bound, seconds=dt,
                support=None if res.x is None else np.flatnonzero(np.round(res.x[:ne]) > 0.5).tolist())


def stim_search(circ, maxdet=4, maxdeg=6):
    t0 = time.time()
    errs = circ.search_for_undetectable_logical_errors(
        dont_explore_detection_event_sets_with_size_above=maxdet,
        dont_explore_edges_with_degree_above=maxdeg,
        dont_explore_edges_increasing_symptom_degree=False,
        canonicalize_circuit_errors=True)
    return len(errs), time.time() - t0, errs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('n', type=int)
    ap.add_argument('rounds', type=int)
    ap.add_argument('--noise', default='SD6')
    ap.add_argument('--trials', type=int, default=60)
    ap.add_argument('--milp', type=float, default=0)
    ap.add_argument('--stim', default='')
    a = ap.parse_args()
    out = dict(n=a.n, rounds=a.rounds, noise=a.noise)
    st, tags, info = N.compile_circuit(a.n, a.rounds, a.noise, 1e-3, x_dets=False)
    dem = st.detector_error_model(decompose_errors=False)
    H, pri, L = R.dem_matrices(dem)
    degs = np.asarray(H.sum(axis=0)).ravel()
    out['dem'] = dict(n_det=int(H.shape[0]), n_err=int(H.shape[1]), max_col_degree=int(degs.max()),
                      col_degree_hist={int(k): int(v) for k, v in zip(*np.unique(degs, return_counts=True))})
    print(json.dumps(out['dem']), flush=True)
    t0 = time.time()
    w, j, supp = bposd_search(H, L, trials=a.trials)
    out['bposd'] = dict(weight=w, obs=j, support=supp, seconds=time.time() - t0)
    print('BP+OSD search: min weight %d (observable %d) %.0fs' % (w, j, time.time() - t0), flush=True)
    if a.milp > 0:
        out['milp'] = []
        for jj in range(L.shape[0]):
            r = milp(H, L, jj, a.milp)
            out['milp'].append(r)
            print('MILP obs %d: status %d weight %s bound %s %.0fs %s' % (jj, r['status'], r['weight'],
                  r['dual_bound'], r['seconds'], r['message'][:60]), flush=True)
    if a.stim:
        maxdet, maxdeg = [int(x) for x in a.stim.split(',')]
        k, dt, errs = stim_search(st, maxdet, maxdeg)
        out['stim_search'] = dict(weight=k, seconds=dt, maxdet=maxdet, maxdeg=maxdeg,
                                  errors=[str(e) for e in errs][:40])
        print('stim search_for_undetectable_logical_errors (det<=%d, deg<=%d): %d faults, %.0fs' % (
            maxdet, maxdeg, k, dt), flush=True)
    path = os.path.join(HERE, 'circuit_distance_%d_r%d_%s.json' % (a.n, a.rounds, a.noise))
    with open(path, 'w') as f:
        json.dump(out, f)


if __name__ == '__main__':
    main()
