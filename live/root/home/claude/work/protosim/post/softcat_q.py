"""Qudit-level tolerant rule for Steane-measured catalysts (main session, 2026-10-06).

TL2 (post/softcat.py) counts deviations per check.  A Steane round measures every check of one sector at once from one
ancilla block, so one readout error on block qutrit j deviates every check in the support of column j of H, and
two readout errors in different rounds on different qutrits usually share a check of a high-weight code such as
[[19,1,6]]_3.  TL2 then rejects them although no data error exists.  This rule works per qudit instead:

  * in each round and sector, the set of deviating checks must be empty or equal to the support of one column j of
    H (a weight-1 event on qutrit j: a readout error on block qutrit j, or a data error on qutrit j); otherwise the
    shot is rejected;
  * a shot is rejected if the same (sector, qutrit) is flagged in two or more slots of the shot (a data error
    persists and is flagged in every later slot);
  * the final X-check slot (TMX of the data) is treated like a round; when it flags qutrit j, the final string is
    corrected on j with the weight-1 lookup before lambda is read.

Like TL2 it tolerates one isolated event per qutrit; with doubled check points a transient that spans a check point
is flagged in both rounds of the pair and is rejected, exactly as with TL2.

    R = QuditRule(pir_path)
    ok, fin_corr = R.accept(D, fin)       # D (shots, ndet) 0/1, fin (shots, n) final strings -> bool, corrected
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from post.softcat import parse_pir_records  # noqa: E402


class QuditRule:
    def __init__(self, pir_path):
        recs, cat_data, dets = parse_pir_records(pir_path)
        pos = {q: j for j, q in enumerate(cat_data)}
        meta = json.load(open(pir_path[:-4] + '.meta.json'))['meta']['catalyst']
        self.HX = np.array(meta['HX'], dtype=np.int64) % 3
        self.xL = np.array(meta['xL'], dtype=np.int64) % 3
        self.n = int(meta['n'])
        cat_json = pir_path[:-4] + '.catalyst.json'
        HZ = None
        if os.path.exists(cat_json):
            cj = json.load(open(cat_json))
            if 'HZ' in cj:
                HZ = np.array(cj['HZ'], dtype=np.int64) % 3
        if HZ is None:
            from gadgets.catalyst import ensure_code, arrays
            HX2, HZ, _, _ = arrays(ensure_code(meta['code']))
            assert (np.array(HX2) % 3 == self.HX).all()
        self.HZ = np.array(HZ, dtype=np.int64) % 3
        rows = {'X': {tuple(np.flatnonzero(self.HX[i])): i for i in range(self.HX.shape[0])},
                'Z': {tuple(np.flatnonzero(self.HZ[i])): i for i in range(self.HZ.shape[0])}}
        H = {'X': self.HX, 'Z': self.HZ}
        # slots: (tick, sector) -> {row: detector id}
        slots = {}
        self.prep_strict = []
        for did, (tags, kind, terms) in dets.items():
            if 'CAT' not in tags:
                continue
            if 'CPREP' in tags and 'SOFT' not in tags:
                self.prep_strict.append(did)
                continue
            if not ('PASS' in tags or 'FINAL' in tags or 'CPREP' in tags):
                continue
            links = [recs[r][4] for _, r in terms if recs[r][4] is not None]
            if links and all(l[0] == 'BLK' for l in links):
                sec = links[0][1]
                sup = tuple(sorted(l[2] for l in links))
                tick = max(recs[r][0] for _, r in terms)
            else:
                datr = [recs[r] for _, r in terms if recs[r][2] == 't' and recs[r][3] in pos]
                if not datr or 'FINAL' not in tags:
                    raise RuntimeError('QuditRule: detector %d is not a Steane or final-check detector' % did)
                sec = 'X'
                sup = tuple(sorted(pos[r[3]] for r in datr))
                tick = max(r[0] for r in datr)
            if sup not in rows[sec]:
                raise RuntimeError('QuditRule: detector %d support %s is not a row of H_%s' % (did, sup, sec))
            slots.setdefault((tick, sec), {})[rows[sec][sup]] = did
        self.slots = sorted(slots.items())
        for (tick, sec), m in self.slots:
            if len(m) != H[sec].shape[0]:
                raise RuntimeError('QuditRule: slot %s holds %d of %d checks' % ((tick, sec), len(m), H[sec].shape[0]))
        # fired-set pattern of a weight-1 event on qutrit j: support of column j (distinct for a distance >= 3 code)
        self.colpat = {}
        for sec in 'XZ':
            pats = {}
            for j in range(self.n):
                key = tuple(np.flatnonzero(H[sec][:, j]))
                assert key not in pats, 'two columns with one support'
                pats[key] = j
            self.colpat[sec] = pats
        self.final_tick = max(t for (t, s), _ in self.slots) if self.slots else None
        # weight-1 lookup for the final string: syndrome H_X m -> correction on one qutrit
        self.lut1 = {}
        for j in range(self.n):
            for a in (1, 2):
                e = np.zeros(self.n, dtype=np.int64)
                e[j] = a
                self.lut1[tuple((self.HX @ e) % 3)] = (j, (-a) % 3)

    def accept(self, D, fin=None):
        D = np.asarray(D, dtype=np.uint8)
        S = D.shape[0]
        ok = np.ones(S, dtype=bool)
        if self.prep_strict:
            ok &= ~D[:, self.prep_strict].any(axis=1)
        flagged = [dict() for _ in range(S)]
        for (tick, sec), m in self.slots:
            rows_sorted = sorted(m)
            ids = np.array([m[r] for r in rows_sorted])
            F = D[:, ids]
            nz = F.any(axis=1)
            for i in np.flatnonzero(nz & ok):
                key = tuple(int(rows_sorted[k]) for k in np.flatnonzero(F[i]))
                j = self.colpat[sec].get(key)
                if j is None:
                    ok[i] = False
                    continue
                f = flagged[i]
                if (sec, j) in f:
                    ok[i] = False
                    continue
                f[(sec, j)] = tick
        fin_corr = None
        if fin is not None:
            M = np.array([[int(ch) for ch in s] if isinstance(s, str) else list(s) for s in fin], dtype=np.int64) % 3
            Syn = (M @ self.HX.T) % 3
            for i in range(S):
                if not Syn[i].any():
                    continue
                c = self.lut1.get(tuple(Syn[i]))
                if c is None:
                    ok[i] = False
                    continue
                M[i, c[0]] = (M[i, c[0]] + c[1]) % 3
            fin_corr = M
        return ok, fin_corr

    def lam(self, M):
        return (np.asarray(M, dtype=np.int64) @ self.xL) % 3
