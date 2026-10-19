"""Exact complementary-gap decoder for hypergraph detector error models (set 2, BB outer code).

The BB [[42,6,6]] outer code has weight-8 checks, so a data error flips four checks per round and the decoding
problem of either sector is a hypergraph: the lifted-graph decoders of post/liftgap.py do not apply.  This decoder
solves, for each syndrome s (lambda included as an ordinary detector row with its observed value) and each class c
of observable 0,

    min  sum_j w_j x_j   s.t.  H x = s (mod 2),  L x = c (mod 2),  x binary,

with w_j = ln((1 - p_j) / p_j) over the merged mechanisms of the mirror's detector error model, by integer
programming (HiGHS, persistent model, only the row bounds change between solves).  It returns the lighter class as
the prediction, the weight difference as the gap (dB) and the two optimal mechanism sets, which the loop-sum
posterior (post/loopsum.py) uses.

    hg = HyperGap(mirror, drop_dets=flag_cols)
    pred, gap_db, sols = hg.decode(synd)      # synd: (shots, ndet_mirror) uint8; sols[i] = (x0_support, x1_support)
"""
import math

import numpy as np
from scipy.sparse import csc_matrix, hstack, vstack, identity

INF = float('inf')


class HyperGap:
    def __init__(self, m, drop_dets=(), max_slack=40, merge=True):
        dem = m.circuit.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
        drop = set(int(x) for x in drop_dets)
        keep = [d for d in range(dem.num_detectors) if d not in drop]
        self.keep = np.array(keep, dtype=np.int64)
        row_of = {d: i for i, d in enumerate(keep)}
        lam = [j for j, s_ in enumerate(getattr(m, 'det_src', [])) if s_[0] == 'lam']
        self.lam_row = row_of[lam[0]] if lam and lam[0] in row_of else None
        mech = {}
        for inst in dem.flattened():
            if inst.type != 'error':
                continue
            dset, o = set(), 0
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    dset ^= {t.val}
                elif t.is_logical_observable_id() and t.val == 0:
                    o ^= 1
            dd = tuple(sorted(row_of[x] for x in dset if x in row_of))
            if not dd and not o:
                continue
            p = inst.args_copy()[0]
            key = (dd, o)
            q = mech.get(key)
            if q is None:
                mech[key] = p
            elif merge:
                mech[key] = q + p - 2 * q * p
            else:
                mech[key] = max(q, p)
        self.mech = sorted(mech.items(), key=lambda kv: (kv[0][0], kv[0][1]))
        nd, ne = len(keep), len(self.mech)
        self.nd, self.ne = nd, ne
        rows, cols = [], []
        Lv = np.zeros(ne, dtype=np.uint8)
        pri = np.zeros(ne)
        self.dets_of = []
        for j, ((dd, o), p) in enumerate(self.mech):
            for x in dd:
                rows.append(x)
                cols.append(j)
            Lv[j] = o
            pri[j] = min(max(p, 1e-300), 0.5 - 1e-12)
            self.dets_of.append(np.array(dd, dtype=np.int64))
        self.H = csc_matrix((np.ones(len(rows)), (rows, cols)), shape=(nd, ne))
        self.Hb = self.H.astype(np.uint8).tocsr()
        self.L = Lv
        self.p = pri
        self.w = np.log((1 - pri) / pri)
        lj = np.flatnonzero(Lv)
        Lr = csc_matrix((np.ones(len(lj)), ([0] * len(lj), lj)), shape=(1, ne))
        self.A = vstack([hstack([self.H, -2 * identity(nd, format='csc'), csc_matrix((nd, 1))]),
                         hstack([Lr, csc_matrix((1, nd)), -2 * csc_matrix(np.ones((1, 1)))])]).tocsr()
        self.max_slack = max_slack
        self.cache = {}
        self.nsolve = 0
        self._h = None

    def _model(self):
        if self._h is not None:
            return self._h
        import highspy
        h = highspy.Highs()
        h.setOptionValue('output_flag', False)
        h.setOptionValue('mip_rel_gap', 0.0)
        h.setOptionValue('mip_abs_gap', 1e-7)
        h.setOptionValue('threads', 1)
        nv = self.ne + self.nd + 1
        lo = np.zeros(nv)
        hi = np.concatenate([np.ones(self.ne), np.full(self.nd + 1, float(self.max_slack))])
        h.addVars(nv, lo, hi)
        cost = np.concatenate([self.w, np.zeros(self.nd + 1)])
        h.changeColsCost(nv, np.arange(nv, dtype=np.int32), cost)
        h.changeColsIntegrality(nv, np.arange(nv, dtype=np.int32),
                                np.array([highspy.HighsVarType.kInteger] * nv))
        A = self.A
        nr = A.shape[0]
        z = np.zeros(nr)
        h.addRows(nr, z, z, A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32),
                  A.data.astype(float))
        self._h = h
        self._rows = np.arange(nr, dtype=np.int32)
        self._nr = nr
        return h

    def best(self, s, c):
        """(weight, support) of the lightest mechanism set with syndrome s (kept rows) and observable class c."""
        b = np.concatenate([np.asarray(s, dtype=float), [float(c)]])
        h = self._model()
        self.nsolve += 1
        h.changeRowsBounds(len(b), self._rows, b, b)
        h.run()
        st = h.getModelStatus()
        if h.modelStatusToString(st) != 'Optimal':
            return INF, None
        x = np.array(h.getSolution().col_value[:self.ne])
        sup = np.flatnonzero(x > 0.5)
        return float(self.w[sup].sum()), sup

    def best_any(self, s):
        """(weight, support, class) of the lightest mechanism set with syndrome s, any observable class."""
        b = np.asarray(s, dtype=float)
        h = self._model()
        self.nsolve += 1
        lo = np.concatenate([b, [-1e9]])
        hi = np.concatenate([b, [1e9]])
        h.changeRowsBounds(len(lo), self._rows, lo, hi)
        h.run()
        st = h.getModelStatus()
        if h.modelStatusToString(st) != 'Optimal':
            return INF, None, -1
        x = np.array(h.getSolution().col_value[:self.ne])
        sup = np.flatnonzero(x > 0.5)
        return float(self.w[sup].sum()), sup, int(self.L[sup].sum() % 2)

    def check(self, s, sup, c):
        """verify that support sup has syndrome s and class c."""
        v = np.zeros(self.nd, dtype=np.int64)
        for j in sup:
            v[self.dets_of[j]] ^= 1
        return np.array_equal(v, np.asarray(s, dtype=np.int64)) and int(self.L[sup].sum() % 2) == c

    def decode_one(self, s):
        key = s.tobytes()
        r = self.cache.get(key)
        if r is None:
            w0, x0 = self.best(s, 0)
            w1, x1 = self.best(s, 1)
            r = (w0, w1, x0, x1)
            self.cache[key] = r
        return r

    def decode(self, synd, keep_sols=True):
        synd = np.asarray(synd, dtype=np.uint8)[:, self.keep]
        S = synd.shape[0]
        pred = np.zeros(S, dtype=np.uint8)
        gap = np.zeros(S)
        sols = [None] * S if keep_sols else None
        for i in range(S):
            w0, w1, x0, x1 = self.decode_one(synd[i])
            pred[i] = 1 if w1 < w0 else 0
            lo, hi = min(w0, w1), max(w0, w1)
            if lo == INF:
                gap[i] = 0.0
            elif hi == INF:
                gap[i] = 999.0
            else:
                gap[i] = (hi - lo) * 10.0 / math.log(10.0)
            if keep_sols:
                sols[i] = (x0, x1) if w0 <= w1 else (x1, x0)
        return pred, gap, sols

    def min_logical_db(self):
        w0, w1, _, _ = self.decode_one(np.zeros(self.nd, dtype=np.uint8))
        return (w1 - w0) * 10.0 / math.log(10.0)
