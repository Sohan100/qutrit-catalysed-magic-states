"""Exact minimum-weight complementary-gap decoder by integer programming (main session).

The X-sector decoding problem of the catalysed pass is not graphlike in the way matching needs: the observable depends
on when a column X error happens relative to the CC layers (a time-dependent observable, so some bulk loops flip it),
and the lambda virtual detector (parity of single-gate control flips, 0 in every accepted shot) makes the window
mechanisms hyperedges.  This decoder solves, for each syndrome s and each observable class c,

    min  sum_j w_j x_j   s.t.  H x = s (mod 2),  L x = c (mod 2),  x binary,

with w_j = ln((1 - p_j)/p_j) over the mechanisms of the mirror's detector error model (no decomposition), and
returns the lighter class as the prediction and the weight difference (dB) as the gap.  Mod-2 rows use integer
slacks.  Solved with HiGHS (scipy.optimize.milp); results are cached per syndrome.

    dec = ILPGap(mirror, drop_dets=flag_cols)
    pred, gap_db = dec.decode(synd)          # synd: (shots, ndet_mirror) uint8
"""
import math

import numpy as np
from scipy.optimize import milp, LinearConstraint, Bounds
from scipy.sparse import csc_matrix, hstack, vstack, identity


class ILPGap:
    def __init__(self, m, drop_dets=(), max_slack=60):
        dem = m.circuit.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
        drop = set(int(x) for x in drop_dets)
        keep = [d for d in range(dem.num_detectors) if d not in drop]
        self.keep = np.array(keep, dtype=np.int64)
        row_of = {d: i for i, d in enumerate(keep)}
        errs = []
        for inst in dem.flattened():
            if inst.type != 'error':
                continue
            dset, oset = set(), set()
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    dset ^= {t.val}
                elif t.is_logical_observable_id():
                    oset ^= {t.val}
            dd = sorted(row_of[x] for x in dset if x in row_of)
            if not dd and not oset:
                continue
            errs.append((inst.args_copy()[0], dd, 1 if 0 in oset else 0))
        self.errs = errs
        nd, ne = len(keep), len(errs)
        self.nd, self.ne = nd, ne
        rows, cols = [], []
        for j, (_, dd, _) in enumerate(errs):
            for x in dd:
                rows.append(x)
                cols.append(j)
        H = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(nd, ne))
        lj = [j for j, e in enumerate(errs) if e[2]]
        Lr = csc_matrix((np.ones(len(lj)), ([0] * len(lj), lj)), shape=(1, ne))
        pri = np.array([min(max(e[0], 1e-300), 0.5 - 1e-12) for e in errs])
        self.w = np.log((1 - pri) / pri)
        self.A = vstack([hstack([H, -2 * identity(nd, format='csc'), csc_matrix((nd, 1))]),
                         hstack([Lr, csc_matrix((1, nd)), -2 * csc_matrix(np.ones((1, 1)))])]).tocsc()
        self.cost = np.concatenate([self.w, np.zeros(nd + 1)])
        self.integrality = np.ones(ne + nd + 1)
        self.bounds = Bounds(np.zeros(ne + nd + 1), np.concatenate([np.ones(ne), np.full(nd + 1, max_slack)]))
        self.cache = {}
        self.nsolve = 0

    def _model(self):
        """Persistent HiGHS model (highspy) built once; each solve only changes the row bounds."""
        if getattr(self, '_h', None) is not None:
            return self._h
        try:
            import highspy
        except ImportError:
            self._h = False
            return self._h
        h = highspy.Highs()
        h.setOptionValue('output_flag', False)
        h.setOptionValue('mip_rel_gap', 0.0)
        h.setOptionValue('mip_abs_gap', 1e-7)
        nv = self.ne + self.nd + 1
        lo = np.zeros(nv)
        hi = np.concatenate([np.ones(self.ne), np.full(self.nd + 1, 60.0)])
        h.addVars(nv, lo, hi)
        h.changeColsCost(nv, np.arange(nv, dtype=np.int32), self.cost)
        h.changeColsIntegrality(nv, np.arange(nv, dtype=np.int32),
                                np.array([highspy.HighsVarType.kInteger] * nv))
        A = self.A.tocsr()
        nr = A.shape[0]
        z = np.zeros(nr)
        h.addRows(nr, z, z, A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32), A.data.astype(float))
        self._h = h
        self._rows = np.arange(nr, dtype=np.int32)
        return h

    def best(self, s, c):
        b = np.concatenate([s.astype(float), [float(c)]])
        h = self._model()
        self.nsolve += 1
        if h:
            h.changeRowsBounds(len(b), self._rows, b, b)
            h.run()
            st = h.getModelStatus()
            if str(st).endswith('kOptimal') or h.modelStatusToString(st) == 'Optimal':
                return float(h.getInfo().objective_function_value)
            return float('inf')
        r = milp(self.cost, constraints=LinearConstraint(self.A, b, b), integrality=self.integrality,
                 bounds=self.bounds)
        return float(r.fun) if r.status == 0 else float('inf')

    def decode_one(self, s):
        key = s.tobytes()
        if key not in self.cache:
            w0 = self.best(s, 0)
            w1 = self.best(s, 1)
            self.cache[key] = (w0, w1)
        return self.cache[key]

    def decode(self, synd, nproc=1):
        synd = np.asarray(synd, dtype=np.uint8)[:, self.keep]
        S = synd.shape[0]
        if nproc > 1:
            # solve the distinct uncached syndromes in parallel (fork), then fill the cache
            todo = {}
            for i in range(S):
                k = synd[i].tobytes()
                if k not in self.cache and k not in todo:
                    todo[k] = synd[i]
            if todo:
                import multiprocessing as mp
                keys = list(todo)
                global _ILP_SELF
                _ILP_SELF = self
                self._h = None          # each worker builds its own model
                with mp.get_context('fork').Pool(nproc) as pool:
                    res = pool.map(_ilp_worker, [todo[k] for k in keys], chunksize=8)
                for k, r in zip(keys, res):
                    self.cache[k] = r
                self.nsolve += 2 * len(keys)
        pred = np.zeros(S, dtype=np.uint8)
        gap = np.zeros(S)
        for i in range(S):
            w0, w1 = self.decode_one(synd[i])
            pred[i] = 1 if w1 < w0 else 0
            gap[i] = abs(w1 - w0) * 10.0 / math.log(10.0) if np.isfinite(min(w0, w1)) else 0.0
            if not np.isfinite(max(w0, w1)):
                gap[i] = 999.0 if np.isfinite(min(w0, w1)) else 0.0
        return pred, gap

    def min_logical_db(self):
        w0, w1 = self.decode_one(np.zeros(self.nd, dtype=np.uint8))
        return (w1 - w0) * 10.0 / math.log(10.0)


_ILP_SELF = None


def _ilp_worker(s):
    d = _ILP_SELF
    return (d.best(s, 0), d.best(s, 1))
