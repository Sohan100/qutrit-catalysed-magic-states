"""Reviewer: the LADDER 'stuck control' class (t = 2 + d_X^cat - g_X) on pass72.

1. All lightest X_L of the catalyst (xL plus the span of HX over GF(3)) and the largest overlap g_X of one control's
   CC group with one of them, per noise model.
2. For the control with the largest overlap, force X on it right after its fan-out (it then holds the wrong value
   for its whole group), alone and with an X measurement error on its own flag measurement, through pass72's catalyst
   rule and joint GARI-NMS-8 (force72.Forcer, zero-rate twin under review/tmp), many shots.

    python stuck_p72.py <pir> <q> <shots>
"""
import itertools
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(1, '@QCAT_ROOT@/studies/BB/pass72/code')
from brk import Pir  # noqa: E402
from force72 import Forcer  # noqa: E402


def lightest_xl(cat):
    HX = np.array(cat['HX'], dtype=np.int64) % 3
    xL = np.array(cat['xL'], dtype=np.int64) % 3
    m = HX.shape[0]
    best, sups = None, set()
    for c in itertools.product(range(3), repeat=m):
        v = (xL + np.array(c) @ HX) % 3
        w = int((v != 0).sum())
        if best is None or w < best:
            best, sups = w, set()
        if w == best:
            sups.add(tuple(np.flatnonzero(v)))
    return best, sups


def main():
    pir, q, shots = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    P = Pir(pir)
    cat = json.load(open(pir[:-4] + '.catalyst.json'))
    cat = cat[0] if isinstance(cat, list) else cat
    w, sups = lightest_xl(cat)
    print('lightest X_L weight', w, 'number of supports', len(sups))
    # CC groups per (layer, control): control qubit -> targets, by layer window
    groups = {}
    for L in P.prot['layers']:
        lo, hi = min(L.get('tf', L['t0']), L['t0']) - 1, L['t1'] + 4
        for qb, ops in P.qops.items():
            tg = sorted(o for (t, k, o) in ops if k == 'CC' and lo <= P.orig.get(t, t) <= hi)
            if tg:
                groups[(L['gate'], L['r'], qb)] = tg
    best = []
    for key, tg in groups.items():
        ov = max(len(set(tg) & set(s)) for s in sups)
        best.append((ov, key, tg))
    best.sort(reverse=True)
    gx = best[0][0]
    print('g_X =', gx, '-> stuck-control class t = 2 + d_X - g_X =', 2 + w - gx)
    print('largest overlaps:', [(o, k, P.qn[k[2]], t) for (o, k, t) in best[:6]])
    Fo = Forcer(pir, q, workdir=os.path.join(HERE, 'tmp', 'force'))
    done = 0
    for ov, (gate, r, qb), tg in best:
        if not P.is_copy(qb):
            continue
        # first noise location on the copy after its fan-out op and before its first CC of this layer
        ccs = sorted(t for (t, k, o) in P.qops[qb] if k == 'CC' and o in tg)
        fo = max(t for (t, k, o) in P.qops[qb] if k in ('CXc', 'CXt', 'CZ') and t < ccs[0])
        locs = [x for x in P.qlocs[qb] if fo <= x[0] < ccs[0]]
        x = min(locs)
        tick, op, nl, k, side = x
        if op == 'QDEP2':
            fx = (nl, k, 1, 0, 0, 0) if side == 0 else (nl, k, 0, 0, 1, 0)
        else:
            fx = (nl, k, 1, 0)
        # flag measurement of this copy after the layer: QXERR right before its next M
        ms = sorted(t for (t, kk, o) in P.qops[qb] if kk in ('M', 'MX') and t > ccs[-1])
        fm = None
        if ms:
            cand = [y for y in P.qlocs[qb] if y[1] == 'QXERR' and y[0] == ms[0]]
            if cand:
                fm = (cand[0][2], cand[0][3], 1, 0)
        print('control %s (qubit %d), gate %d layer %d, group %s, overlap %d; X at tick %d (%s), flag measurement tick %s'
              % (P.qn[qb], qb, gate, r, tg, ov, tick, op, ms[:1]))
        for name, fl in (('stuck copy', [fx]), ('stuck copy + flag silenced', [fx, fm] if fm else None)):
            if fl is None:
                continue
            res = Fo.run(fl, shots=shots, seed=9, tag='stuck')
            out = {kk: v for kk, v in res.items() if kk in ('shots', 'rows', 'ps', 'catrule', 'lam', 'ok', 'wrong')}
            if 'F' in res:
                out['F_of_wrong'] = sorted(set(round(f, 3) for f in res['F'] if 1 - f > 1e-6))
            print('   %-28s %s' % (name, json.dumps(out)), flush=True)
        done += 1
        if done >= 3:
            break


if __name__ == '__main__':
    main()
