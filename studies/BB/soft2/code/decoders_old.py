"""Plug-in decoders for one sector of the set-2 pass.

Every decoder is a function

    decode(dem_matrix, priors, syndromes) -> (predictions, soft_scores)

dem_matrix: scipy sparse (nd + 1) x ne, uint8, detector rows then the observable as the LAST row.
priors: (ne,) mechanism probabilities.  syndromes: (S, nd) uint8.
predictions: (S,) uint8 observable flips.  soft_scores: (S,) logical gap in dB (larger = more confident),
inf when only one class has a solution, 0 when the decoder found none.

The logical-gap decoders solve the augmented problem [H; L] x = [s; c] for c = 0 and c = 1 and compare the
weights W_c = sum_{j in x} ln((1 - p_j)/p_j):  prediction = argmin_c W_c,  gap = 10 log10(e) |W_1 - W_0|.
Each decoder function also records, as attributes after a call, `last_plain` (the unforced prediction, decoder on H
alone, where it applies), `last_w` (S, 2) class weights and `last_time` (seconds per unique syndrome).

A new decoder (tesseract, relay-BP, ...) only needs a function with the same signature: wrap it with `forced_gap`
when it decodes a check matrix and returns a correction, or write `decode` directly when it returns its own score.
"""
import math
import time

import numpy as np

DB = 10.0 / math.log(10.0)


def _weights(priors):
    p = np.clip(np.asarray(priors, dtype=float), 1e-300, 0.5 - 1e-12)
    return np.log((1 - p) / p)


def _check(Haug, x, target):
    v = (Haug @ x.astype(np.uint8)) % 2
    return np.array_equal(np.asarray(v).ravel().astype(np.uint8), target)


def forced_gap(make_solver, name, plain=True):
    """make_solver(pcm, priors) -> solve(syndrome) -> correction (ne,) 0/1 array.  Returns the plug-in decode()."""

    def decode(dem_matrix, priors, syndromes):
        Haug = dem_matrix.tocsr().astype(np.uint8)
        H = Haug[:-1]
        Lrow = np.asarray(Haug[-1].todense()).ravel().astype(np.uint8)
        w = _weights(priors)
        aug = make_solver(Haug, priors)
        pl = make_solver(H, priors) if plain else None
        S = syndromes.shape[0]
        pred = np.zeros(S, dtype=np.uint8)
        gap = np.zeros(S)
        W = np.full((S, 2), np.inf)
        plain_pred = np.zeros(S, dtype=np.uint8)
        memo = {}
        t0 = time.time()
        for i in range(S):
            s = np.asarray(syndromes[i], dtype=np.uint8)
            key = s.tobytes()
            r = memo.get(key)
            if r is None:
                Wc = [np.inf, np.inf]
                for c in (0, 1):
                    tgt = np.concatenate([s, [c]]).astype(np.uint8)
                    x = np.asarray(aug(tgt), dtype=np.uint8)
                    if _check(Haug, x, tgt):
                        Wc[c] = float(w[x.astype(bool)].sum())
                pp = 0
                if pl is not None:
                    x = np.asarray(pl(s), dtype=np.uint8)
                    pp = int(Lrow[x.astype(bool)].sum() % 2)
                r = (Wc, pp)
                memo[key] = r
            Wc, pp = r
            W[i] = Wc
            plain_pred[i] = pp
        dt = time.time() - t0
        lo = np.minimum(W[:, 0], W[:, 1])
        hi = np.maximum(W[:, 0], W[:, 1])
        pred = (W[:, 1] < W[:, 0]).astype(np.uint8)
        gap = np.where(np.isinf(lo), 0.0, np.where(np.isinf(hi), np.inf, (hi - lo) * DB))
        decode.last_plain = plain_pred if plain else pred
        decode.last_w = W
        decode.last_time = dt / max(1, len(memo))
        decode.last_unique = len(memo)
        decode.last_total_time = dt
        return pred, gap

    decode.name = name
    return decode


# ------------------------------------------------------------------------------------------------ BP+OSD, BP+LSD
def bposd(osd_order=10, bp_method='minimum_sum', osd_method='osd_cs', max_iter=60, ms_scaling_factor=0.75):
    def make(pcm, priors):
        from ldpc import BpOsdDecoder
        d = BpOsdDecoder(pcm.astype(np.uint8), error_channel=list(priors), max_iter=max_iter, bp_method=bp_method,
                         ms_scaling_factor=ms_scaling_factor, osd_method=osd_method, osd_order=osd_order)
        return d.decode
    tag = {'minimum_sum': 'ms', 'product_sum': 'ps'}[bp_method]
    return forced_gap(make, 'bposd_%s%d_%s' % ({'osd_cs': 'cs', 'osd_e': 'e', 'osd0': ''}.get(osd_method, osd_method),
                                               osd_order, tag))


def bplsd(lsd_order=0, bp_method='minimum_sum', lsd_method='lsd_cs', max_iter=60, ms_scaling_factor=0.75):
    def make(pcm, priors):
        from ldpc import BpLsdDecoder
        d = BpLsdDecoder(pcm.astype(np.uint8), error_channel=list(priors), max_iter=max_iter, bp_method=bp_method,
                         ms_scaling_factor=ms_scaling_factor, lsd_method=lsd_method, lsd_order=lsd_order)
        return d.decode
    tag = {'minimum_sum': 'ms', 'product_sum': 'ps'}[bp_method]
    return forced_gap(make, 'bplsd%d_%s' % (lsd_order, tag))


# ------------------------------------------------------------------------------------------------ exact min weight
class _Ilp:
    """min sum w_j x_j  s.t.  A x = t (mod 2), x binary, by HiGHS with integer slacks (as post/hypergap.py)."""

    def __init__(self, pcm, priors, time_limit=60.0):
        import highspy
        from scipy.sparse import csc_matrix, hstack, identity
        A0 = pcm.tocsc().astype(float)
        self.A0 = A0.tocsr()
        nr, ne = A0.shape
        self.ne, self.nr = ne, nr
        self.w = _weights(priors)
        A = hstack([A0, -2 * identity(nr, format='csc')]).tocsr()
        h = highspy.Highs()
        h.setOptionValue('output_flag', False)
        h.setOptionValue('mip_rel_gap', 0.0)
        h.setOptionValue('mip_abs_gap', 1e-7)
        h.setOptionValue('threads', 1)
        h.setOptionValue('time_limit', float(time_limit))
        rowdeg = np.asarray(A0.sum(axis=1)).ravel()
        nv = ne + nr
        lo = np.zeros(nv)
        hi = np.concatenate([np.ones(ne), np.floor(rowdeg / 2.0) + 1])
        h.addVars(nv, lo, hi)
        cost = np.concatenate([self.w, np.zeros(nr)])
        h.changeColsCost(nv, np.arange(nv, dtype=np.int32), cost)
        h.changeColsIntegrality(nv, np.arange(nv, dtype=np.int32), np.array([highspy.HighsVarType.kInteger] * nv))
        z = np.zeros(nr)
        h.addRows(nr, z, z, A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32), A.data.astype(float))
        self.h = h
        self.rows = np.arange(nr, dtype=np.int32)
        self.nonopt = 0

    def __call__(self, target, hint=None):
        b = np.asarray(target, dtype=float)
        h = self.h
        h.changeRowsBounds(len(b), self.rows, b, b)
        if hint is not None:
            # warm start from a feasible correction (BP+OSD): x and its integer slacks t = (A x - b) / 2
            import highspy
            hx = np.asarray(hint, dtype=float)
            ax = np.asarray(self.A0 @ hx).ravel()
            sol = highspy.HighsSolution()
            sol.col_value = list(np.concatenate([hx, (ax - b) / 2.0]))
            sol.value_valid = True
            h.setSolution(sol)
        h.run()
        st = h.modelStatusToString(h.getModelStatus())
        x = np.zeros(self.ne, dtype=np.uint8)
        if st != 'Optimal':
            self.nonopt += 1
            if st not in ('Time limit reached',):
                return x
        sol = np.array(h.getSolution().col_value[:self.ne])
        x[sol > 0.5] = 1
        return x


def ilp(time_limit=60.0, warm=True):
    """exact minimum weight per class; warm=True starts HiGHS from the BP+OSD (osd_cs 10) forced solution."""
    def make(pcm, priors):
        solver = _Ilp(pcm, priors, time_limit=time_limit)
        if not warm:
            return solver
        from ldpc import BpOsdDecoder
        bp = BpOsdDecoder(pcm.astype(np.uint8), error_channel=list(priors), max_iter=60, bp_method='minimum_sum',
                          ms_scaling_factor=0.75, osd_method='osd_cs', osd_order=10)

        def solve(target):
            x0 = np.asarray(bp.decode(np.asarray(target, dtype=np.uint8)), dtype=np.uint8)
            ok = _check(pcm, x0, np.asarray(target, dtype=np.uint8))
            return solver(target, hint=x0 if ok else None)
        solve.solver = solver
        return solve
    return forced_gap(make, 'ilp_mw', plain=False)


# ------------------------------------------------------------------------------------------------ cluster statistics
def cluster_stats(alpha=2.0, max_iter=60):
    """Cluster-statistics score in the spirit of arXiv:2510.05795: BP+LSD (lsd_cs, order 0) on H, then over the final
    LSD clusters C the norms  ||size||_a = (sum_C |C|^a)^(1/a)  and  ||llr||_a = (sum_C (sum_{j in C} w_j)^a)^(1/a)
    with w_j = ln((1-p_j)/p_j).  A shot where BP converges has no cluster (norm 0).  soft = -||llr||_a (larger = more
    confident).  last_aux holds (size norm, llr norm) per shot.  The prediction is BP+LSD's."""

    def decode(dem_matrix, priors, syndromes):
        from ldpc import BpLsdDecoder
        Haug = dem_matrix.tocsr().astype(np.uint8)
        H = Haug[:-1]
        Lrow = np.asarray(Haug[-1].todense()).ravel().astype(np.uint8)
        w = _weights(priors)
        d = BpLsdDecoder(H, error_channel=list(priors), max_iter=max_iter, bp_method='minimum_sum',
                         ms_scaling_factor=0.75, lsd_method='lsd_cs', lsd_order=0)
        d.set_do_stats(True)
        S = syndromes.shape[0]
        pred = np.zeros(S, dtype=np.uint8)
        aux = np.zeros((S, 2))
        memo = {}
        t0 = time.time()
        for i in range(S):
            s = np.asarray(syndromes[i], dtype=np.uint8)
            key = s.tobytes()
            r = memo.get(key)
            if r is None:
                e = np.asarray(d.decode(s), dtype=np.uint8)
                pp = int(Lrow[e.astype(bool)].sum() % 2)
                sizes, llrs = [], []
                if not d.converge:
                    for c in d.statistics.get('individual_cluster_stats', {}).values():
                        if c.get('absorbed_by_cluster', -1) >= 0:
                            continue
                        fb = c.get('final_bits', [])
                        if not fb:
                            continue
                        sizes.append(len(fb))
                        llrs.append(float(w[np.asarray(fb, dtype=np.int64)].sum()))
                sn = float(np.sum(np.power(sizes, alpha)) ** (1 / alpha)) if sizes else 0.0
                ln = float(np.sum(np.power(llrs, alpha)) ** (1 / alpha)) if llrs else 0.0
                r = (pp, sn, ln)
                memo[key] = r
            pred[i] = r[0]
            aux[i] = r[1:]
        dt = time.time() - t0
        decode.last_plain = pred
        decode.last_w = np.full((S, 2), np.nan)
        decode.last_aux = aux
        decode.last_time = dt / max(1, len(memo))
        decode.last_unique = len(memo)
        return pred, -aux[:, 1]

    decode.name = 'cluster'
    return decode


REGISTRY = {
    'clu2': lambda: cluster_stats(2.0),
    'osd0_ms': lambda: bposd(0, 'minimum_sum'),
    'osd7_ms': lambda: bposd(7, 'minimum_sum'),
    'osd10_ms': lambda: bposd(10, 'minimum_sum'),
    'osd20_ms': lambda: bposd(20, 'minimum_sum'),
    'osd0_ps': lambda: bposd(0, 'product_sum'),
    'osd10_ps': lambda: bposd(10, 'product_sum'),
    'osde7_ms': lambda: bposd(7, 'minimum_sum', osd_method='osd_e'),
    'lsd0_ms': lambda: bplsd(0, 'minimum_sum'),
    'lsd10_ms': lambda: bplsd(10, 'minimum_sum'),
    'lsd10_ps': lambda: bplsd(10, 'product_sum'),
    'ilp': lambda: ilp(warm=True),
    'ilp_cold': lambda: ilp(warm=False),
}


def get(name):
    return REGISTRY[name]()
