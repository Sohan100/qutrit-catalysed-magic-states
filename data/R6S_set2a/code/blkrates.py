"""Injection rates of persistent catalyst data errors by the Steane ancilla blocks (agent R6S).

The catalyst posterior's creation rates rho(j, c) count only noise on the catalyst data qutrits.  An ancilla block
whose factory accepts it with a residual error (or whose qutrit is hit before its coupling) copies that error onto a
data qutrit at the coupling: X-type errors from an X block (block control), Z-type errors from a Z block (block
target).  The single-fault census shots show this directly: a fault whose record is a run of one qutrit's column
from slot c to the end of a sector (and nothing else) created a persistent error on that qutrit in interval c.
This script sums the fault probabilities of such shots per (sector, qutrit, interval), separately for faults on
data qutrits (already in rho) and on block qutrits (missing from rho).
    python3 blkrates.py <pir> <out.json> <census stem> [<census stem> ...]
(census stem: <stem>.single.jsonl and <stem>.faults.json from census_fac.sh or R3S's census)"""
import json
import os
import sys
from collections import defaultdict

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, '/tmp/claude-0/decstudy/R4S_set2a/code')
import r4env  # noqa: E402,F401
from slots import Slots  # noqa: E402
from locmap import LocMap  # noqa: E402

NP = {'TDEP1': 8, 'TDEP2': 80, 'TXERR': 2, 'TZERR': 2, 'HDEP2': 35, 'QDEP1': 3, 'QDEP2': 15, 'QXERR': 1, 'QZERR': 1}


def main():
    pir, out = sys.argv[1], sys.argv[2]
    SL = Slots(pir)
    L = LocMap(pir)
    acc = {'blk': defaultdict(float), 'data': defaultdict(float), 'mix': defaultdict(float)}
    nshot = 0
    for st in sys.argv[3:]:
        faults = json.load(open(st + '.faults.json'))
        rows = []
        with open(st + '.single.jsonl') as fh:
            for l in fh:
                d = json.loads(l)
                if d.get('st') != 'completed':
                    continue
                rows.append((d['s'], d['det']))
        if not rows:
            continue
        D = np.zeros((len(rows), 402), np.uint8)
        for k, (_, det) in enumerate(rows):
            D[k, det] = 1
        CC = SL.colcodes(SL.codes(D))
        for k, (sidx, _) in enumerate(rows):
            loc, kp, op, tick, stt = faults[sidx][:5]
            r = L.locs[loc][4]
            pf = r / NP[op]
            tg = L.locs[loc][3]
            qts = list(tg) if op.startswith('T') else ([tg[1]] if op == 'HDEP2' else [])
            nd = sum(1 for t in qts if L.qrole_t(t).startswith('cat'))
            kind = 'data' if (qts and nd == len(qts)) else ('blk' if nd == 0 else 'mix')
            hits = []
            for s in 'XZ':
                c = CC[s][k]
                nz = np.flatnonzero(c != -1)
                if not len(nz):
                    continue
                c0 = int(nz[0])
                j = int(c[c0])
                if j >= 0 and np.all(c[c0:] == j):
                    hits.append((s, j, c0))
                else:
                    hits.append(None)
            if any(h is None for h in hits):
                nshot += 1
                continue                 # a sector with flags that are not one clean run: not counted
            for s, j, c0 in hits:        # each sector on its own (a mixed error counts in both, as rho does)
                acc[kind]['%s,%d,%d' % (s, j, c0)] += pf
            nshot += 1
    res = {kind: dict(sorted(v.items())) for kind, v in acc.items()}
    tot = {kind: sum(v.values()) for kind, v in acc.items()}
    json.dump(dict(rates=res, total=tot, n_completed=nshot, pir=pir), open(out, 'w'), indent=0)
    print('completed census shots %d; persistent-run probability summed: %s' % (nshot, tot))
    for kind in acc:
        by = defaultdict(float)
        for key, v in acc[kind].items():
            s, j, c = key.split(',')
            by[(s, int(c))] += v
        print(kind, ' '.join('%s%d:%.2g' % (s, c, v) for (s, c), v in sorted(by.items())))


if __name__ == '__main__':
    main()
