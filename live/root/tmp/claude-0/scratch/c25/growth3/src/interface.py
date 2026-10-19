"""Interface inference of the joint decoder (agent G3).

Split model.  A noiseless virtual measurement of every S check of one type at the hand-over point between the pass
and the growth splits the joint detector I_t = (first growth record of t) xor (last noisy pass record of t) into
F_t (virtual xor last pass record) and G_t (first growth record xor virtual), I_t = F_t xor G_t.  No noise location
touches both sides, so the split decoding graph is the disjoint union of
  * the production mirror of the pass (post/mirror.py, the same options as post/soft.py), whose FINAL detector of t is
    exactly F_t (the ideal final round is that virtual measurement), and
  * the growth from a perfect patch (growth.Growth.standalone_circuit), whose first-round detector of t (the old
    check t, or the D x D check that t is merged into) is exactly G_t,
joined by one zero-weight edge F_t -- G_t per S check (the unknown value of t at the hand-over).  Minimum-weight
matching on this graph with the observed syndrome (F_t := I_t, G_t := 0) returns, through one observable per
zero-weight edge, the set u of edges it uses: F_t = I_t xor u_t on the pass side and G_t = u_t on the growth side.

    IM = InterfaceMatcher(sector, mirror, G, oi)
    u = IM.infer(msyn, gsyn)        # msyn: mirror syndromes with the FINAL columns already set to I; gsyn: growth
                                    # syndromes of the sector (standalone order) with the first-round columns of the
                                    # S checks set to 0.  u: (S, K) uint8, K = number of S checks of this type
    IM.final_cols, IM.g_cols, IM.checks   # per S check t: mirror column of F_t, standalone growth column of G_t
"""
import numpy as np
import pymatching
import stim


class InterfaceMatcher:
    def __init__(self, sector, mirror, G, oi, drop=None):
        self.sector = sector
        typ = 'Z' if sector == 'X' else 'X'
        self.typ = typ
        nchk = oi.HZ.shape[0] if typ == 'Z' else oi.HX.shape[0]
        col_of = {src: j for j, src in enumerate(mirror.det_src) if src[0] == 'pir'}
        circ, sel = G.standalone_circuit(sector)
        gpos = {j: k for k, j in enumerate(sel)}
        gref = {}
        for j in sel:
            d = G.dets[j]
            if d['ref'] is not None:
                assert d['ref'][0] == typ and d['round'] == 0
                gref[d['ref'][1]] = gpos[j]
        self.checks = list(range(nchk))
        self.final_cols = np.array([col_of[('pir', oi.final[(typ, t)][0])] for t in self.checks], dtype=np.int64)
        self.g_cols = np.array([gref[t] for t in self.checks], dtype=np.int64)
        self.sel = np.array(sel, dtype=np.int64)
        drop = set(int(x) for x in (drop if drop is not None else getattr(mirror, 'flag_cols', [])))
        nm = len(mirror.det_src)
        self.nm = nm
        dm = mirror.graphlike_dem()
        assert dm.num_detectors == nm
        dg = circ.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
        self.ng = dg.num_detectors
        out = stim.DetectorErrorModel()
        ndrop = 0
        for dem, off in ((dm, 0), (dg, nm)):
            for inst in dem.flattened():
                if inst.type != 'error':
                    continue
                tg = []
                bad = False
                for t in inst.targets_copy():
                    if t.is_separator():
                        tg.append(t)
                    elif t.is_relative_detector_id():
                        if off == 0 and t.val in drop:
                            bad = True
                        tg.append(stim.target_relative_detector_id(t.val + off))
                if bad:
                    ndrop += 1
                    continue
                # strip separators at the ends / doubled ones left by removed observables
                clean = []
                for t in tg:
                    if t.is_separator() and (not clean or clean[-1].is_separator()):
                        continue
                    clean.append(t)
                while clean and clean[-1].is_separator():
                    clean.pop()
                if not any(t.is_relative_detector_id() for t in clean):
                    continue
                out.append(stim.DemInstruction('error', inst.args_copy(), clean))
        for k, t in enumerate(self.checks):
            out.append(stim.DemInstruction('error', [0.5], [stim.target_relative_detector_id(int(self.final_cols[k])),
                                                           stim.target_relative_detector_id(nm + int(self.g_cols[k])),
                                                           stim.target_logical_observable_id(k)]))
        self.ndrop = ndrop
        self.dem = out
        self.matching = pymatching.Matching.from_detector_error_model(out)
        self.K = len(self.checks)

    def infer(self, msyn, gsyn):
        S = msyn.shape[0]
        X = np.zeros((S, self.nm + self.ng), dtype=np.uint8)
        X[:, :self.nm] = msyn
        X[:, self.nm:] = gsyn
        if S == 0:
            return np.zeros((0, self.K), dtype=np.uint8)
        u = self.matching.decode_batch(X)
        return np.asarray(u, dtype=np.uint8)[:, :self.K]
