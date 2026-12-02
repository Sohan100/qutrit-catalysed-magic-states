"""Reviewer: test pass72's claim 3 class, a catalyst Z_L made before gate 1 plus a control flip in one gate.

We build a lightest Z_L of the catalyst (zL plus the span of HZ over GF(3)), place it on idle TDEP1 locations right
before the first gate-1 CC of each support qutrit, and combine it with (a) a zero-syndrome single-gate flip (the
X1 X2 bracket of brk.py) and (b) a single X on the column qubit right after its gate-1 layer that stays (one fault,
seen by the outer checks). Engine trace mode, raw F without decoding.

    python zl_test.py <engine> <pir> <nseed> <r>
"""
import itertools
import json
import os
import sys
import tempfile

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from brk import Pir, fline, summarize  # noqa: E402


def lightest_zl(cat):
    HZ = np.array(cat['HZ'], dtype=np.int64) % 3
    zL = np.array(cat['zL'], dtype=np.int64) % 3
    m = HZ.shape[0]
    best = None
    if m <= 13:
        it = itertools.product(range(3), repeat=m)
    else:
        rng = np.random.default_rng(1)
        it = (tuple(rng.integers(0, 3, m)) for _ in range(400000))
    for c in it:
        v = (zL + np.array(c) @ HZ) % 3
        w = int((v != 0).sum())
        if best is None or w < best[0]:
            best = (w, v.copy())
    return best


def main():
    engine, pir, nseed, r = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    P = Pir(pir)
    cat = json.load(open(pir[:-4] + '.catalyst.json'))
    cat = cat[0] if isinstance(cat, list) else cat
    w, v = lightest_zl(cat)
    supp = [j for j in range(len(v)) if v[j]]
    print('PIR', pir, 'catalyst', cat.get('name'), 'dZ', cat.get('dZ'), 'lightest Z_L weight', w, 'support', supp,
          'exponents', [int(v[j]) for j in supp])
    # catalyst qutrit j of the code is qutrit j of the PIR (CATALYST line lists 0..n-1)
    T1 = min(min(P.cct[j]) for j in range(len(v)) if j in P.cct)
    lastm = max([t for t in P.tmeas if t < T1], default=-1)
    zf = {1: [], 2: []}
    ticks = []
    for j in supp:
        first = min(P.cct[j])
        cand = [x for x in P.tlocs[j] if lastm < x[0] < first]
        x = max(cand)
        ticks.append(x[0])
        for s in (1, 2):
            zf[s].append('%d %d 0 %d' % (x[2], x[3], (s * int(v[j])) % 3))
    print('gate 1 starts at tick', T1, 'last catalyst measurement before it', lastm, 'Z_L fault ticks', ticks)
    b1, b2 = P.bracket(r, 0), P.bracket(r, 1)
    X1, X2, X3, X4 = fline(b1['Xb']), fline(b1['Xa']), fline(b2['Xb']), fline(b2['Xa'])
    seeds = list(range(3001, 3001 + nseed))
    wd = tempfile.mkdtemp(prefix='zl_', dir=os.environ.get('BRK_TMP', None))
    for s in (1, 2):
        summarize(P, engine, 'Z_L^%d' % s, zf[s], seeds, wd)
        summarize(P, engine, 'Z_L^%d + X1 X2 (gate-1 flip)' % s, zf[s] + [X1, X2], seeds, wd)
        summarize(P, engine, 'Z_L^%d + X3 X4 (gate-2 flip)' % s, zf[s] + [X3, X4], seeds, wd)
        summarize(P, engine, 'Z_L^%d + X2 (stays)' % s, zf[s] + [X2], seeds, wd)
    summarize(P, engine, 'X2 alone (stays)', [X2], seeds, wd)
    summarize(P, engine, 'X1 alone (stays)', [X1], seeds, wd)


if __name__ == '__main__':
    main()
