"""Reviewer: the bracketed sets and the Z_L + flip sets through the LADDER production acceptance and decoder
(LADDER/exact/code: PirMap, evaluate with protosim_x multi mode, Dec = t60t calls). Read-only use of that code.

    python zl_dec.py <pir> <q> <f1 json> <per> <r> <r2>
Prints, per set: accepted-and-failing fraction, 1-F values and scores g (dB) of the failing seeds.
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
from zl_test import lightest_zl  # noqa: E402
from pirmap import PirMap  # noqa: E402
from minimize import evaluate  # noqa: E402
from dec import Dec  # noqa: E402


def main():
    pir, q, f1, per, r, r2 = sys.argv[1], float(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), \
        int(sys.argv[6])
    P = Pir(pir)
    M = PirMap(pir)
    flat = {(L['line'], L['target']): L['loc'] for L in M.locs}

    def X(loc):
        tick, op, nl, k, side = loc
        e = [1, 0, 0, 0] if side == 0 else [0, 0, 1, 0]
        return [flat[(nl, k)]] + e

    b1, b2 = P.bracket(r, 0), P.bracket(r, 1)
    c2 = P.bracket(r2, 1)
    X1, X2, X3, X4 = X(b1['Xb']), X(b1['Xa']), X(b2['Xb']), X(b2['Xa'])
    Y3, Y4 = X(c2['Xb']), X(c2['Xa'])
    cat = json.load(open(pir[:-4] + '.catalyst.json'))
    cat = cat[0] if isinstance(cat, list) else cat
    w, v = lightest_zl(cat)
    supp = [j for j in range(len(v)) if v[j]]
    zl = []
    for j in supp:
        first = min(P.cct[j])
        x = max(t for t in P.tlocs[j] if t[0] < first)
        zl.append([flat[(x[2], x[3])], 0, int(v[j]) % 3, 0, 0])
    sets = collections.OrderedDict()
    sets['X1 X2 X3 X4'] = [X1, X2, X3, X4]
    sets['X1 X2 on r, X3 X4 on r2'] = [X1, X2, Y3, Y4]
    sets['X1 X2 X3'] = [X1, X2, X3]
    sets['X1 X2 X4'] = [X1, X2, X4]
    sets['X1 X3 X4'] = [X1, X3, X4]
    sets['X2 X3 X4'] = [X2, X3, X4]
    sets['X1 X4'] = [X1, X4]
    sets['X2 X3'] = [X2, X3]
    sets['X1 X3'] = [X1, X3]
    sets['X2 X4'] = [X2, X4]
    sets['X1 X2'] = [X1, X2]
    sets['Z_L (weight %d)' % w] = zl
    sets['Z_L + X3 X4'] = zl + [X3, X4]
    sets['Z_L + X2 (stays)'] = zl + [X2]
    D = Dec(pir, q, f1)
    names = list(sets)
    res = evaluate(pir, D, M, [sets[n] for n in names], per, os.path.join(os.environ.get('BRK_TMP', '.'), 'zd'))
    print('PIR', pir, 'q', q, 'column', r, 'second column', r2, 'per', per)
    for n, rr in zip(names, res):
        c = collections.Counter(zip(rr[2], rr[3]))
        print('  %-28s faults %d  accepted %d/%d  acc-and-fail %.3f  %s' % (
            n, len(sets[n]), rr[1], per, rr[0] / per,
            ' '.join('1-F=%g,g=%.1f:%d' % (a, b, k) for (a, b), k in sorted(c.items(), key=lambda t: -t[1])[:4])),
            flush=True)


if __name__ == '__main__':
    main()
