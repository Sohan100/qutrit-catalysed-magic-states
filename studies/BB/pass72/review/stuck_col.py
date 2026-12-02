"""Reviewer: 'stuck column' sets on pass72. X on a column qubit after its fan-out and X again before its unfan flip
the controls of the column's own CC group B only (no flag sees it). With a lightest X_L that overlaps B in g_X
qutrits, d_X - g_X more catalyst faults can complete an X_L component: t = 2 + d_X - g_X (LADDER class 2 without the
flag silencer). Forced through pass72's catalyst rule and joint GARI-NMS-8 (force72.Forcer), many shots.

    python stuck_col.py <pir> <q> <shots> [max sets]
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
    best, reps = None, []
    for c in itertools.product(range(3), repeat=HX.shape[0]):
        v = (xL + np.array(c) @ HX) % 3
        w = int((v != 0).sum())
        if best is None or w < best:
            best, reps = w, []
        if w == best:
            reps.append(v.copy())
    return best, reps


def xfault(loc):
    tick, op, nl, k, side = loc
    if op == 'QDEP2':
        return (nl, k, 1, 0, 0, 0) if side == 0 else (nl, k, 0, 0, 1, 0)
    if op == 'HDEP2':
        return (nl, k, 1, 0, 0, 0)
    return (nl, k, 1, 0)


def main():
    pir, q, shots = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    maxsets = int(sys.argv[4]) if len(sys.argv) > 4 else 6
    P = Pir(pir)
    cat = json.load(open(pir[:-4] + '.catalyst.json'))
    cat = cat[0] if isinstance(cat, list) else cat
    w, reps = lightest_xl(cat)
    cands = []
    for r, c in sorted(P.branchq.items()):
        cc = sorted((t, o) for (t, k, o) in P.qops[c] if k == 'CC')
        ticks = [t for t, o in cc]
        gap = int(np.argmax(np.diff(ticks))) + 1
        for g, part in ((0, cc[:gap]), (1, cc[gap:])):
            B = sorted(set(o for t, o in part))
            tfirst, tlast = part[0][0], part[-1][0]
            for v in reps:
                supp = set(np.flatnonzero(v))
                ov = len(supp & set(B))
                cands.append((ov, r, c, g, B, tfirst, tlast, v))
    T2 = min(c[5] for c in cands if c[3] == 1)       # first gate-2 CC tick
    if os.environ.get('COMP') == 'pre2':
        # the LADDER's c2 sets: the stuck layer is the last gate-1 layer, completion right before gate 2
        lastr = max(P.branchq)
        cands = [c for c in cands if c[3] == 0 and c[1] == lastr]
    cands.sort(key=lambda x: -x[0])
    gx = cands[0][0]
    print('lightest X_L weight %d, %d representatives; largest column-group overlap g_X = %d -> t = 2 + d_X - g_X = %d'
          % (w, len(reps), gx, 2 + w - gx))
    Fo = Forcer(pir, q, workdir=os.path.join(HERE, 'tmp', 'force'))
    seen = 0
    for ov, r, c, g, B, tfirst, tlast, v in cands:
        if ov < gx or seen >= maxsets:
            break
        hs = [t for (t, k, o) in P.qops[c] if k == 'H']
        before = [x for x in P.qlocs[c] if x[0] < tfirst and not any(x[0] < h < tfirst for h in hs)]
        fo_ops = [t for (t, k, o) in P.qops[c] if k in ('CXc', 'CXt', 'CZ') and o is not None and P.is_copy(o)
                  and t < tfirst]
        lastfo = max(fo_ops)
        Xs_c = [x for x in before if x[0] >= lastfo]
        uf_ops = [t for (t, k, o) in P.qops[c] if k in ('CXc', 'CXt', 'CZ') and o is not None and P.is_copy(o)
                  and t > tlast]
        firstuf = min(uf_ops)
        Xu_c = [x for x in P.qlocs[c] if tlast <= x[0] < firstuf and x[1] != 'HDEP2']
        if not Xs_c or not Xu_c:
            print('column', r, 'gate', g, 'no clean stick/unstick locations')
            continue
        Xs, Xu = xfault(min(Xs_c)), xfault(max(Xu_c))
        rest = [j for j in np.flatnonzero(v) if j not in B]
        comp = {}
        for e in (1, 2):
            fl = []
            for j in rest:
                loc = max(x for x in P.tlocs[j] if x[0] <= T2 - 3) if os.environ.get('COMP') == 'pre2' else min(x for x in P.tlocs[j] if x[0] > tlast)
                fl.append((loc[2], loc[3], (e * int(v[j])) % 3, 0))
            comp[e] = fl
        print('column r=%d qubit %d gate %d group %s overlap %d, stick at %d, unstick at %d, completion on %s'
              % (r, c, g, B, ov, min(Xs_c)[0], max(Xu_c)[0], rest), flush=True)
        for name, fl in (('stick + unstick', [Xs, Xu]), ('stick + unstick + X^1 completion', [Xs, Xu] + comp[1]),
                         ('stick + unstick + X^2 completion', [Xs, Xu] + comp[2])):
            res = Fo.run(fl, shots=shots, seed=13, tag='stuckcol')
            out = {kk: vv for kk, vv in res.items() if kk in ('shots', 'rows', 'ps', 'catrule', 'lam', 'ok', 'wrong')}
            if 'F' in res:
                out['F_wrong'] = sorted(set(round(f, 3) for f in res['F'] if 1 - f > 1e-6))
            print('   %-36s faults %d %s' % (name, len(fl), json.dumps(out)), flush=True)
        seen += 1


if __name__ == '__main__':
    main()
