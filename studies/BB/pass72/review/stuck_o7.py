"""Reviewer: control for stuck_col.py on the surface pass o7c33 (LADDER production acceptance and decoder), where the
LADDER found the stuck-copy class at about 1/81 per completion. Same stick / unstick / completion construction on the
column qubit's own group.

    python stuck_o7.py <pir> <q> <f1 json> <per> [max sets]
"""
import collections
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(1, '@QCAT_ROOT@/studies/LADDER/exact/code')
from brk import Pir  # noqa: E402
from stuck_col import lightest_xl  # noqa: E402
from pirmap import PirMap  # noqa: E402
from minimize import evaluate  # noqa: E402
from dec import Dec  # noqa: E402


def main():
    pir, q, f1, per = sys.argv[1], float(sys.argv[2]), sys.argv[3], int(sys.argv[4])
    maxsets = int(sys.argv[5]) if len(sys.argv) > 5 else 4
    P = Pir(pir)
    M = PirMap(pir)
    flat = {(L['line'], L['target']): L['loc'] for L in M.locs}
    cat = json.load(open(pir[:-4] + '.catalyst.json'))
    cat = cat[0] if isinstance(cat, list) else cat
    w, reps = lightest_xl(cat)
    sets = collections.OrderedDict()

    def split(c):
        cc = sorted((t, o) for (t, k, o) in P.qops[c] if k == 'CC')
        g = int(np.argmax(np.diff([t for t, o in cc]))) + 1
        return cc[:g], cc[g:]
    T2 = min(split(c)[1][0][0] for c in P.branchq.values())
    order = sorted(P.branchq.items(), reverse=os.environ.get('COMP') == 'pre2')
    for r, c in order:
        cc = sorted((t, o) for (t, k, o) in P.qops[c] if k == 'CC')
        ticks = [t for t, o in cc]
        gap = int(np.argmax(np.diff(ticks))) + 1
        part = cc[:gap]
        B = sorted(set(o for t, o in part))
        tfirst, tlast = part[0][0], part[-1][0]
        fo = max(t for (t, k, o) in P.qops[c] if k in ('CXc', 'CXt', 'CZ') and o is not None and P.is_copy(o)
                 and t < tfirst)
        uf = min(t for (t, k, o) in P.qops[c] if k in ('CXc', 'CXt', 'CZ') and o is not None and P.is_copy(o)
                 and t > tlast)
        xs = min(x for x in P.qlocs[c] if fo <= x[0] < tfirst)
        xu = max(x for x in P.qlocs[c] if tlast <= x[0] < uf and (x[1] != 'HDEP2' or x[0] == tlast))

        def X(loc):
            tick, op, nl, k, side = loc
            return [flat[(nl, k)]] + ([1, 0, 0, 0] if side == 0 else [0, 0, 1, 0])
        best = max(reps, key=lambda v: len(set(np.flatnonzero(v)) & set(B)))
        ov = len(set(np.flatnonzero(best)) & set(B))
        rest = [j for j in np.flatnonzero(best) if j not in B]
        for e in (1, 2):
            comp = []
            for j in rest:
                loc = max(x for x in P.tlocs[j] if x[0] <= T2 - 3) if os.environ.get('COMP') == 'pre2' else min(x for x in P.tlocs[j] if x[0] > tlast)
                comp.append([flat[(loc[2], loc[3])], (e * int(best[j])) % 3, 0, 0, 0])
            sets['col r=%d group %s ov %d stick+unstick+X^%d on %s' % (r, B, ov, e, rest)] = [X(xs), X(xu)] + comp
        sets['col r=%d stick+unstick only' % r] = [X(xs), X(xu)]
        if len(sets) >= 3 * maxsets:
            break
    D = Dec(pir, q, f1)
    names = list(sets)
    res = evaluate(pir, D, M, [sets[n] for n in names], per, os.path.join(os.environ.get('BRK_TMP', '.'), 'so7'))
    print('PIR', pir, 'lightest X_L weight', w, 'per', per)
    for n, rr in zip(names, res):
        c = collections.Counter(zip(rr[2], rr[3]))
        print('  %-58s acc-and-fail %.4f  %s' % (n, rr[0] / per, ' '.join('1-F=%g,g=%.1f:%d' % (a, b, k) for (a, b), k
                                                                        in sorted(c.items(), key=lambda t: -t[1])[:3])),
              flush=True)


if __name__ == '__main__':
    main()
