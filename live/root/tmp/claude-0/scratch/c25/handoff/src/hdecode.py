"""Surface-code decoder of the hand-off with a complementary gap (agent G12).

The decoding graph of each target sector is built from stim's detector error model of the whole hand-off circuit
(variant 'model', cats prepared in line with the factory's noise).  Mechanisms that touch a source detector (SRC0,
SRCF, SRC) are left out: the strict rules reject such shots, or the pass decoder handles the source part.  The cat
parities are projected out: a mechanism keeps its target detectors and its observable, and in sector 'Z' it also
keeps, as labels, the cat parities CAT_2..CAT_r it flips.  Sector 'X' (X checks, Z errors) predicts observable 1
(Z-type output error), sector 'Z' (Z checks, X errors) predicts observable 0.

Why the labels.  An X fault on a column qubit of the target between CZ_j and CZ_{j+1} flips the target's Z checks and
mu_{j+1}, ..., mu_r, so it also flips CAT_{j+1}.  Two such faults in one interval leave every cat parity unchanged,
and a fault in interval j with j cat faults on cats 1..j does too.  A decoder without these crossings, or one that
ignores which interval a crossing sits in, fails on two faults.  The decoder therefore reports, for its matching, the
parity of the cat-parity labels, and the hand-off accepts a shot only if it equals the measured CAT_2..CAT_r
(hsim.rule_masks).  The output error is then a = kappa_r + (column crossings after CZ_r, truth + decoder) + the source
crossings, kappa_r the cat faults on cat r (DESIGN.md, section 6), so a failure needs r faults or a failure of the
15 x 15 code.

The complementary gap follows post/mirror.py: every observable-flipping component is moved onto boundary edges by
relabelling detectors (BFS), rerouted to a virtual node L, and the two classes are the matchings with L = 0 and L = 1.

    dec = TargetDecoder(circuit, meta)
    pred, gap_db, labels = dec.decode(det_flips_bool, sector)   # det_flips: (shots, num_detectors)
"""
import collections, math
import numpy as np
import stim
import pymatching


class SectorGap:
    def __init__(self, edges, nd, nlab=0):
        """edges: list of (p, dets tuple (1 or 2 local ids), obs bit, label bitmask).  Edges with the same (dets, obs)
        are merged (independent probabilities) and keep the label of their most likely member."""
        merged = {}; labp = {}
        for e in edges:
            p, ds, ob = e[:3]
            lab = e[3] if len(e) > 3 else 0
            key = (ds, ob)
            q = merged.get(key, 0.0)
            merged[key] = q + p - 2 * q * p
            d = labp.setdefault(key, {})
            d[lab] = d.get(lab, 0.0) + p
        self.lab = {k: max(v.items(), key=lambda kv: kv[1])[0] for k, v in labp.items()}
        self.p_minor_labels = sum(sum(v.values()) - max(v.values()) for v in labp.values())
        self.nlab = nlab
        adj = collections.defaultdict(list)
        for (ds, ob), p in merged.items():
            if len(ds) == 2:
                adj[ds[0]].append((ds[1], ob)); adj[ds[1]].append((ds[0], ob))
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
        self.T = np.array([tbit.get(d, 0) for d in range(nd)], dtype=np.uint8)
        m = pymatching.Matching()
        nbad, pbad = 0, 0.0
        L = nd
        for (ds, ob), p in merged.items():
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            w = math.log((1 - p) / p)
            lab = self.lab[(ds, ob)]
            fid = set(k for k in range(nlab) if (lab >> k) & 1)
            if len(ds) == 2:
                o2 = ob ^ int(self.T[ds[0]]) ^ int(self.T[ds[1]])
                if o2:
                    nbad += 1; pbad += p
                    continue
                m.add_edge(ds[0], ds[1], fault_ids=fid, weight=w, error_probability=p, merge_strategy='independent')
            else:
                o2 = ob ^ int(self.T[ds[0]])
                if o2:
                    m.add_edge(ds[0], L, fault_ids=fid, weight=w, error_probability=p, merge_strategy='independent')
                else:
                    m.add_boundary_edge(ds[0], fault_ids=fid, weight=w, error_probability=p,
                                        merge_strategy='independent')
        self.m = m
        self.nd = nd
        self.nbad, self.pbad = nbad, pbad

    def decode(self, synd):
        """Empty syndromes take the fast path: prediction 0, no labels, gap = the weight of the lightest logical
        class.  Returns pred, gap (dB) and the labels (shots, nlab) of the lighter matching."""
        synd = np.asarray(synd, dtype=np.uint8)
        S = synd.shape[0]
        pred = np.zeros(S, dtype=np.uint8); gap = np.zeros(S); labs = np.zeros((S, self.nlab), dtype=np.uint8)
        nz = np.flatnonzero(synd.any(axis=1))
        if len(nz) < S:
            if getattr(self, 'empty_gap', None) is None:
                X = np.zeros((1, self.nd + 1), dtype=np.uint8); X[0, self.nd] = 1
                _, w1 = self.m.decode_batch(X, return_weights=True)
                self.empty_gap = float(w1[0]) * 10.0 / math.log(10.0)
            gap[:] = self.empty_gap
        if len(nz):
            sy = synd[nz]
            X = np.zeros((len(nz), self.nd + 1), dtype=np.uint8)
            X[:, :self.nd] = sy
            p0, w0 = self.m.decode_batch(X, return_weights=True)
            X[:, self.nd] = 1
            p1, w1 = self.m.decode_batch(X, return_weights=True)
            w0 = np.asarray(w0, float); w1 = np.asarray(w1, float)
            sT = ((sy.astype(np.int64) @ self.T.astype(np.int64)) % 2).astype(np.uint8)
            one = w1 < w0
            pred[nz] = one.astype(np.uint8) ^ sT
            gap[nz] = np.abs(w1 - w0) * 10.0 / math.log(10.0)
            if self.nlab:
                p0 = np.asarray(p0, dtype=np.uint8).reshape(len(nz), -1)[:, :self.nlab]
                p1 = np.asarray(p1, dtype=np.uint8).reshape(len(nz), -1)[:, :self.nlab]
                labs[nz] = np.where(one[:, None], p1, p0)
        return pred, gap, labs


class TargetDecoder:
    def __init__(self, circuit, meta, verbose=True):
        cls = meta['det_class']; sec = meta['det_sector']
        nd = circuit.num_detectors
        assert len(cls) == nd
        tgt = np.array([c == 'TGT' for c in cls])
        src = np.array([c in ('SRC0', 'SRCF', 'SRC') for c in cls])
        self.cat_ids = [d for d in range(nd) if cls[d] == 'CAT']          # CAT_2..CAT_r in order
        catpos = {d: k for k, d in enumerate(self.cat_ids)}
        self.idx = {s: np.flatnonzero(np.array([x == s for x in sec]) & tgt) for s in 'XZ'}
        loc = {s: {int(d): i for i, d in enumerate(self.idx[s])} for s in 'XZ'}
        obs_of = {'X': 1, 'Z': 0}
        dem = circuit.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
        parts = []          # (p, sector, dets tuple (global ids), obs bit, label mask)
        dropped = [0, 0.0]
        kappa = {}          # cat-parity signature -> largest probability, mechanisms without target detectors
        for inst in dem.flattened():
            if inst.type != 'error':
                continue
            p = inst.args_copy()[0]
            ds = [t.val for t in inst.targets_copy() if t.is_relative_detector_id()]
            obs = set(t.val for t in inst.targets_copy() if t.is_logical_observable_id())
            if any(src[d] for d in ds):
                dropped[0] += 1; dropped[1] += p
                continue
            lab = 0
            for d in ds:
                if d in catpos:
                    lab ^= 1 << catpos[d]
            if lab and not any(tgt[d] for d in ds):
                kappa[lab] = max(kappa.get(lab, 0.0), p)
            for s in 'XZ':
                dd = tuple(sorted(d for d in ds if tgt[d] and sec[d] == s))
                ob = 1 if obs_of[s] in obs else 0
                if dd or ob:
                    parts.append((p, s, dd, ob, lab if s == 'Z' else 0))
        # graphlike pieces known from mechanisms with at most two detectors in a sector
        known = {s: collections.defaultdict(set) for s in 'XZ'}
        for p, s, dd, ob, lab in parts:
            if 1 <= len(dd) <= 2:
                known[s][dd].add((ob, lab))
        edges = {'X': [], 'Z': []}
        weird = [0, 0.0]; decomp = [0, 0.0]
        def split(s, dd, ob, lab):
            """partition dd into known pieces of size 1 or 2 whose observables and labels add up to (ob, lab)"""
            if not dd:
                return [] if (ob == 0 and lab == 0) else None
            a = dd[0]
            rest = dd[1:]
            cands = [((a,), rest)] + [((a, b) if a < b else (b, a), tuple(x for x in rest if x != b)) for b in rest]
            for piece, rem in sorted(cands, key=lambda c: -len(c[0])):
                for o, l in known[s].get(piece, ()):
                    sub = split(s, rem, ob ^ o, lab ^ l)
                    if sub is not None:
                        return [(piece, o, l)] + sub
            return None
        for p, s, dd, ob, lab in parts:
            if not dd:
                weird[0] += 1; weird[1] += p        # observable flip without any target detector
                continue
            if len(dd) <= 2:
                edges[s].append((p, tuple(loc[s][d] for d in dd), ob, lab))
                continue
            sp = split(s, dd, ob, lab)
            if sp is None:
                weird[0] += 1; weird[1] += p
                continue
            decomp[0] += 1; decomp[1] += p
            for piece, o, l in sp:
                edges[s].append((p, tuple(loc[s][d] for d in piece), o, l))
        self.nlab = len(self.cat_ids)
        self.sec = {'X': SectorGap(edges['X'], len(self.idx['X'])),
                    'Z': SectorGap(edges['Z'], len(self.idx['Z']), nlab=self.nlab),
                    # the gap of sector Z: without the crossings between two CZs, see decode()
                    'Zwf': SectorGap([e for e in edges['Z'] if e[3] == 0], len(self.idx['Z']))}
        # cheapest flip of every mu_k by cat faults (mu_1..mu_r together flip observable 0 with no syndrome)
        r = self.nlab + 1
        sigs = [1] + [(1 << (k - 2)) | (1 << (k - 1)) for k in range(2, r)] + [1 << (r - 2)] if r >= 2 else []
        wk = []
        for sg in sigs:
            q = kappa.get(sg, 0.0)
            wk.append(math.log((1 - q) / q) if q > 0 else math.inf)
        self.w_kappa = float(sum(wk))
        self.gap_kappa_db = self.w_kappa * 10.0 / math.log(10.0)
        self.notes = dict(dropped_mechanisms=dropped, odd_components=weird, decomposed=decomp,
                          conflicts={s: (self.sec[s].nbad, self.sec[s].pbad) for s in 'XZ'},
                          minor_label_probability=self.sec['Z'].p_minor_labels, gap_kappa_db=self.gap_kappa_db,
                          nd={s: len(self.idx[s]) for s in 'XZ'}, cat_labels=self.nlab)
        if verbose:
            print('TargetDecoder:', self.notes, flush=True)

    def decode(self, det, sector):
        """det: (shots, num_detectors) bool/uint8.  Returns (pred of the sector's observable, gap in dB, labels):
        labels (shots, r-1) are the cat-parity labels CAT_2..CAT_r of the lighter matching (sector 'Z'), empty for
        sector 'X'.

        Gap of sector Z.  On the full graph a crossing between two CZs plus the two round-1 measurement faults next to
        it is a cheap path to the other class, which the label check would reject.  So where the labels are zero we
        take the gap on the graph without those crossings, capped by the cheapest flip of every mu_k by cat faults,
        and keep the full graph's gap elsewhere.  The prediction always comes from the full graph."""
        syn = np.asarray(det)[:, self.idx[sector]]
        if sector != 'Z':
            return self.sec[sector].decode(syn)
        pred, gap, labs = self.sec['Z'].decode(syn)
        pw, gw, _ = self.sec['Zwf'].decode(syn)
        use = ~labs.any(axis=1) & (pw == pred)
        gap = np.where(use, np.minimum(gw, self.gap_kappa_db), gap)
        return pred, gap, labs

    def cat_observed(self, det):
        return np.asarray(det)[:, self.cat_ids].astype(np.uint8)
