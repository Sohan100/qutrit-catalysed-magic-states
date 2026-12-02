# Slot structure of Steane-measured catalysts (agent R2J_steane, 2026-10-09).
# Per sector, the time-ordered slots of the qudit rule (post/softcat_q.py) with their detector ids in row order, and
# per shot the slot codes: -1 empty, j >= 0 the fired set equals the support of column j of H, -2 any other set.
import os, sys
import numpy as np
for _p in ('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim'):
    if os.path.isdir(_p) and _p not in sys.path:
        sys.path.insert(0, _p)
from post.softcat_q import QuditRule


class Slots:
    def __init__(self, pir):
        self.qr = qr = QuditRule(pir)
        self.H = {'X': qr.HX, 'Z': qr.HZ}
        self.n = qr.n
        self.sl = {'X': [], 'Z': []}          # per sector: list of (tick, det ids in row order)
        for (tick, sec), m in qr.slots:
            rows = sorted(m)
            self.sl[sec].append((tick, np.array([m[r] for r in rows], dtype=np.int64)))
        self.r = {s: self.H[s].shape[0] for s in 'XZ'}
        self.cmap = {}
        for s in 'XZ':
            r = self.r[s]
            cm = np.full(1 << r, -2, dtype=np.int64)
            cm[0] = -1
            for j in range(self.n):
                code = int(sum(1 << i for i in np.flatnonzero(self.H[s][:, j])))
                cm[code] = j
            self.cmap[s] = cm
        self.K = {s: len(self.sl[s]) for s in 'XZ'}
        self.ticks = {s: [t for t, _ in self.sl[s]] for s in 'XZ'}
        # weight <= 2 syndrome table of H (the ternary Golay code is perfect: every syndrome has one such error;
        # for other codes the table holds the first minimum-weight error found)
        self.syn_codes = {}
        for s in 'XZ':
            self.syn_codes[s] = self._codes(s)

    def _codes(self, s):
        """bit-support code -> list of (weight, error vector) of weight <= 2 with that fired set (any amplitudes)"""
        H = self.H[s]
        r = H.shape[0]
        out = {}
        n = self.n
        for j in range(n):
            for a in (1, 2):
                v = (a * H[:, j]) % 3
                c = int(sum(1 << i for i in np.flatnonzero(v)))
                out.setdefault(c, []).append(((j, a),))
        for j in range(n):
            for k in range(j + 1, n):
                for a in (1, 2):
                    for b in (1, 2):
                        v = (a * H[:, j] + b * H[:, k]) % 3
                        c = int(sum(1 << i for i in np.flatnonzero(v)))
                        out.setdefault(c, []).append(((j, a), (k, b)))
        return out

    def codes(self, D):
        """D (S, ndet) -> dict sector -> (S, K) int bit codes of the fired check sets"""
        out = {}
        for s in 'XZ':
            C = np.zeros((D.shape[0], self.K[s]), dtype=np.int64)
            for k, (_, ids) in enumerate(self.sl[s]):
                C[:, k] = (D[:, ids].astype(np.int64) << np.arange(len(ids))).sum(axis=1)
            out[s] = C
        return out

    def colcodes(self, C):
        return {s: self.cmap[s][C[s]] for s in 'XZ'}
