"""Fast X-sector complementary gap for the catalysed pass (main session).

The X-sector observable O = Obar_hom + tau, where Obar_hom = Zbar at the end (homological) and tau = parity of
column X errors before their gate-1 reference (a label on column mechanisms).  lambda (parity of single-gate control
flips) is a second label; an odd lambda costs w_q = ln((1-q)/q) (the catalyst's verdict is wrong with probability q).
Every graph edge (detector pair or single detector) can carry several versions (tau, lambda) with their own
probabilities, e.g. a zmid detection pair of a column qubit is either an X before gate 1 (tau 1, lambda 0) or after it
(tau 0, lambda 1).

Decoding: the two matching solutions of the homological graph (merged versions, L-node trick for Obar_hom) give the
supports; on each support a 4-state dynamic program over the versions of its edges gives the best weight for every
(tau, lambda) parity; the best weight of each O class is the minimum over both supports.  This is exact whenever
the optimal solutions use one of the two supports, which holds unless versions of very different weights compete
across different supports; it is checked against the exact integer program (post/ilpdec.py).

    fg = FastGapX(pir_path, drop_det_ids, lam_soft=1e-6, tref='g1', rejw='layers')
    pred, gap = fg.decode(synd)          # synd from fg.m.syndromes(D) (same detector order as the soft analyzer)
"""
import collections
import math

import numpy as np
import stim


def _w(p):
    p = min(max(p, 1e-300), 0.5 - 1e-12)
    return math.log((1 - p) / p)


class FastGapX:
    def __init__(self, pir_path, drop_dets=(), lam_soft=1e-6, tref='g1', rejw='layers', cat_z=0.0, window=False):
        import pymatching
        from post.mirror import build_mirror
        m = build_mirror(pir_path, 'X', cat_z=cat_z, reject_windows=rejw, lam_det=True, window=window, tref=tref,
                         lam_soft=0.0, split_obs=True)
        self.m = m
        lam = None
        for j, src in enumerate(m.det_src):
            if src[0] == 'lam':
                lam = j
        self.lam = lam
        drop = set(int(x) for x in drop_dets)
        self.wq = _w(lam_soft) if lam_soft > 0 else float('inf')
        dem = m.circuit.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True,
                                             ignore_decomposition_failures=True)
        nd = dem.num_detectors
        self.nd = nd
        vers = collections.defaultdict(lambda: collections.defaultdict(float))   # key -> (L0, lam, L1) -> p
        ohom = {}
        nconf = 0
        nhyper = [0, 0.0]
        for inst in dem.flattened():
            if inst.type != 'error':
                continue
            comps = [[]]
            for t in inst.targets_copy():
                if t.is_separator():
                    comps.append([])
                else:
                    comps[-1].append(t)
            net_d, l0, l1 = set(), 0, 0
            for comp in comps:
                for t in comp:
                    if t.is_relative_detector_id():
                        net_d ^= {t.val}
                    elif t.is_logical_observable_id():
                        if t.val == 0:
                            l0 ^= 1
                        else:
                            l1 ^= 1
            if net_d & drop:
                continue
            lamf = 0
            if lam is not None and lam in net_d:
                lamf = 1
                net_d = net_d - {lam}
            p = inst.args_copy()[0]
            if not net_d:
                continue
            if len(net_d) > 2:
                # rare hyperedges: split by stim's components (labels follow the component carrying them)
                nhyper[0] += 1
                nhyper[1] += p
                first = True
                for comp in comps:
                    ds = tuple(sorted(t.val for t in comp if t.is_relative_detector_id() and t.val != lam))
                    if not ds:
                        continue
                    c0 = int(any(t.is_logical_observable_id() and t.val == 0 for t in comp))
                    c1 = int(any(t.is_logical_observable_id() and t.val == 1 for t in comp))
                    lf = int(any(t.is_relative_detector_id() and t.val == lam for t in comp))
                    q = vers[ds][(c0, lf, c1)]
                    vers[ds][(c0, lf, c1)] = q + p - 2 * q * p
                continue
            key = tuple(sorted(net_d))
            q = vers[key][(l0, lamf, l1)]
            vers[key][(l0, lamf, l1)] = q + p - 2 * q * p
        # canonical homological label of each edge: L1 of its most probable version; a version's tau is then
        # L0 xor the canonical label, so that O = O_hom(support) + sum of tau holds for every version
        for key, vs in vers.items():
            best = max(vs.items(), key=lambda kv: kv[1])
            ohom[key] = best[0][2]
            nconf += sum(1 for (a, l, b) in vs if b != ohom[key])
        tv = {}
        for key, vs in vers.items():
            d2 = collections.defaultdict(float)
            for (a, l, b), pv in vs.items():
                t = a ^ ohom[key]
                q = d2[(t, l)]
                d2[(t, l)] = q + pv - 2 * q * pv
            tv[key] = dict(d2)
        self.vers = tv
        self.ohom = ohom
        self.notes = dict(minor_ohom_versions=nconf, hyperedges=nhyper[0], hyper_p=nhyper[1])
        # homological graph with the L-node trick on Obar_hom
        edges = []
        for key, vs in self.vers.items():
            ptot = 0.0
            for pv in vs.values():
                ptot = ptot + pv - 2 * ptot * pv
            edges.append((ptot, key, ohom[key]))
        adj = collections.defaultdict(list)
        for p, ds, ob in edges:
            if len(ds) == 2:
                adj[ds[0]].append((ds[1], ob))
                adj[ds[1]].append((ds[0], ob))
        tbit = {}
        for s0 in range(nd):
            if s0 in tbit:
                continue
            tbit[s0] = 0
            dq = collections.deque([s0])
            while dq:
                u = dq.popleft()
                for v, ob in adj[u]:
                    if v not in tbit:
                        tbit[v] = tbit[u] ^ ob
                        dq.append(v)
        out = stim.DetectorErrorModel()
        nbad = 0
        self.edge_of = {}
        for p, ds, ob in edges:
            if len(ds) == 2:
                if ob ^ tbit[ds[0]] ^ tbit[ds[1]]:
                    nbad += 1
                    continue
                out.append(stim.DemInstruction('error', [p], [stim.target_relative_detector_id(x) for x in ds]))
            else:
                tg = [stim.target_relative_detector_id(ds[0])]
                if ob ^ tbit[ds[0]]:
                    tg.append(stim.target_relative_detector_id(nd))
                out.append(stim.DemInstruction('error', [p], tg))
        out.append(stim.DemInstruction('detector', [], [stim.target_relative_detector_id(nd)]))
        self.notes['homological_conflicts'] = nbad
        self.T = np.array([tbit.get(d, 0) for d in range(nd)], dtype=np.uint8)
        self.dec = pymatching.Matching.from_detector_error_model(out)
        # per key: list of (weight, tau, lam) versions
        self.vw = {k: [(_w(pv), t, l) for (t, l), pv in vs.items()] for k, vs in self.vers.items()}

    def _key(self, u, v):
        nd = self.nd
        if v < 0 or v == nd:
            return (int(u),)
        if u == nd:
            return (int(v),)
        a, b = sorted((int(u), int(v)))
        return (a, b)

    def _support_classes(self, X, k, sT):
        """Best weight per O class for the matching solution of syndrome row X (L node = k)."""
        edges = self.dec.decode_to_edges_array(X)
        # DP over (tau, lam) parities
        INF = float('inf')
        dp = {(0, 0): 0.0}
        for u, v in edges:
            key = self._key(int(u), int(v))
            vw = self.vw.get(key)
            if vw is None:
                return None
            nd2 = {}
            for (t0, l0), w0 in dp.items():
                for w, t, l in vw:
                    st = (t0 ^ t, l0 ^ l)
                    val = w0 + w
                    if val < nd2.get(st, INF):
                        nd2[st] = val
            dp = nd2
        ohom = k ^ sT                    # O_hom class of this support
        best = {}
        for (t, l), val in dp.items():
            if l:
                val = val + self.wq
            c = ohom ^ t
            if val < best.get(c, INF):
                best[c] = val
        return best

    def decode(self, synd):
        synd = np.asarray(synd, dtype=np.uint8)
        S = synd.shape[0]
        nd = self.nd
        sT = ((synd.astype(np.int64) @ self.T.astype(np.int64)) % 2).astype(np.uint8)
        pred = np.zeros(S, dtype=np.uint8)
        gap = np.zeros(S)
        X = np.zeros(nd + 1, dtype=np.uint8)
        nfail = 0
        for i in range(S):
            X[:nd] = synd[i]
            best = {}
            for k in (0, 1):
                X[nd] = k
                try:
                    b = self._support_classes(X, k, int(sT[i]))
                except ValueError:
                    b = None
                if b is None:
                    continue
                for c, v in b.items():
                    if v < best.get(c, float('inf')):
                        best[c] = v
            w0, w1 = best.get(0, float('inf')), best.get(1, float('inf'))
            if not np.isfinite(min(w0, w1)):
                nfail += 1
                continue
            pred[i] = 1 if w1 < w0 else 0
            gap[i] = abs(w1 - w0) * 10 / math.log(10) if np.isfinite(max(w0, w1)) else 999.0
        self.notes['decode_failures'] = nfail
        return pred, gap
