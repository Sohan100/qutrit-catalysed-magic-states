"""Time-like tolerant catalyst rule (main session).

Catalyst cycle detectors must be absolute (builder knob cat_abs=True), so a detector fires exactly when its check
deviates from 0 in that cycle.  Each catalyst check (identified by its ancilla qutrit; the final-check detectors of the
X-hat checks continue the series of the corresponding ancilla) gives a time series of fired/not fired.  The rule
rejects a shot iff some check deviates in two consecutive slots (a persistent data error).  Isolated deviations
(measurement-type faults) are accepted, and so is a deviation in the last slot of a series.

    cat = CatalystSeries(pir_path)
    ok = cat.accept(fired_det_ids)              # one shot
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)


def parse_pir_records(path):
    """record index -> (tick, op, kind 'q'/'t', qudit, catlink); catalyst data ids; detectors id -> (tags, kind, terms).
    catlink is (type, support tuple of catalyst positions) for records with a QLINK_CAT link, else None."""
    recs = {}
    rec = 0
    tick = -1
    cat_data = []
    dets = {}
    pending = None
    for line in open(path):
        f = line.split()
        if not f or f[0].startswith('#'):
            continue
        if f[0] == 'TICK':
            tick += 1
            continue
        if f[0] == 'CATALYST':
            cat_data = [int(x) for x in f[4:] if not x.startswith('init')]
            continue
        if f[0] == 'QLINK_CAT':
            pending = (f[2], tuple(sorted(int(x.split(':')[0]) for x in f[3:])))
            continue
        if f[0] == 'QLINK_CATBLOCK':
            # Steane EC block (main session 2026-10-06): the next TM/TMX measures an n2-qutrit ancilla block whose
            # j-th record pairs with catalyst position j; each record carries ('BLK', type, j)
            pending = ('BLK', f[1])
            continue
        if f[0] in ('M', 'MX', 'TM', 'TMX'):
            kind = 't' if f[0].startswith('T') else 'q'
            for jj, q in enumerate(f[1:]):
                link = pending if (pending is not None and f[0] in ('TM', 'TMX')) else None
                if link is not None and link[0] == 'BLK':
                    link = ('BLK', link[1], jj)
                recs[rec] = (tick, f[0], kind, int(q), link)
                rec += 1
            if f[0] in ('TM', 'TMX'):
                pending = None
            continue
        if f[0] == 'DET':
            terms = [(int(x.split(':')[0]), int(x.split(':')[1])) for x in f[4:]]
            dets[int(f[1])] = (set(f[2].split(',')), f[3], terms)
    return recs, cat_data, dets


class CatalystSeries:
    """Per catalyst check (keyed by (type, support positions), so alternating ancilla sets form one series), the
    time-ordered list of its PASS detectors; the final-check detectors of the X-hat checks (data supports) continue
    the series of the X check with the same support."""

    def __init__(self, pir_path):
        recs, cat_data, dets = parse_pir_records(pir_path)
        pos = {q: j for j, q in enumerate(cat_data)}
        series = {}
        self.prep = []
        for did, (tags, kind, terms) in dets.items():
            if 'CAT' not in tags:
                continue
            if 'CPREP' in tags and 'SOFT' not in tags:
                self.prep.append(did)
                continue
            if 'CPREP' in tags:
                tags = tags | {'PASS'}       # soft preparation round (cat_prep_soft): first slot of its series
            if not ('PASS' in tags or 'FINAL' in tags):
                continue
            links = [recs[r][4] for _, r in terms if recs[r][4] is not None]
            if links and all(l[0] == 'BLK' for l in links):
                # Steane syndrome row: one block, key (check type, support positions), the same key as the
                # final-check detector of an X-hat check with that support
                if len(set(l[1] for l in links)) != 1 or len(links) != len(terms):
                    raise RuntimeError('catalyst detector %d mixes blocks %s' % (did, links))
                key = (links[0][1], tuple(sorted(l[2] for l in links)))
                tick = max(recs[r][0] for _, r in terms)
                series.setdefault(key, []).append((tick, did))
                continue
            if links:
                if len(set(links)) != 1:
                    raise RuntimeError('catalyst detector %d mixes checks %s' % (did, links))
                key = links[0]
                tick = max(recs[r][0] for _, r in terms)
            else:
                # final-check detector: terms on catalyst data records (TMX); key by the support positions
                datr = [recs[r] for _, r in terms if recs[r][2] == 't' and recs[r][3] in pos]
                if not datr or 'FINAL' not in tags:
                    raise RuntimeError('cannot key catalyst detector %d' % did)
                key = ('X', tuple(sorted(pos[r[3]] for r in datr)))
                tick = max(r[0] for r in datr)
            series.setdefault(key, []).append((tick, did))
        self.series = {k: [d for _, d in sorted(v)] for k, v in series.items()}
        pairs = []
        for k, ds in self.series.items():
            for a, b in zip(ds[:-1], ds[1:]):
                pairs.append((a, b))
        self.pairs = np.array(pairs, dtype=np.int64).reshape(-1, 2)
        self.ndet = max(dets) + 1 if dets else 0

    def accept_matrix(self, D):
        """D: (shots, ndet) 0/1 fired matrix -> (shots,) bool: no catalyst check deviates in two consecutive slots
        and no catalyst preparation detector fired."""
        D = np.asarray(D, dtype=np.uint8)
        ok = np.ones(D.shape[0], dtype=bool)
        if len(self.pairs):
            bad = (D[:, self.pairs[:, 0]] & D[:, self.pairs[:, 1]]).any(axis=1)
            ok &= ~bad
        if self.prep:
            ok &= ~D[:, self.prep].any(axis=1)
        return ok

    def accept_matrix2(self, D):
        """Rule TL2 (sparse checking): reject iff some catalyst check deviates in two or more slots of its series
        (anywhere, not only consecutively) or a catalyst preparation detector fired.  A data error persists, so it
        deviates in every later slot; a measurement error deviates once.  Counting any two slots also rejects a
        data error whose later deviations are masked by measurement errors."""
        D = np.asarray(D, dtype=np.uint8)
        ok = np.ones(D.shape[0], dtype=bool)
        for key, ds in self.series.items():
            if len(ds) >= 2:
                ok &= D[:, ds].sum(axis=1) < 2
        if self.prep:
            ok &= ~D[:, self.prep].any(axis=1)
        return ok
