"""Exact code distance by MILP (scipy HiGHS):  d_Z = min_j min{|z| : H_X z = 0, xbar_j . z = 1}, and the same for X.

  python code_distance.py <n> [time_limit_per_milp]
A proven optimum for every j is a lower bound matching the logicals we found, so d is exact.
"""
import sys
sys.dont_write_bytecode = True
import json
import os
import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from circuit_distance import milp  # noqa: E402


def main(n, tl=600.0):
    d = json.load(open(os.path.join(HERE, 'logicals_%d.json' % n)))
    N = d['n']
    def mat(rows):
        M = np.zeros((len(rows), N), dtype=np.uint8)
        for i, s in enumerate(rows):
            M[i, list(s)] = 1
        return sp.csr_matrix(M)
    HX, HZ = sp.csc_matrix(np.array(d['HX'], dtype=np.uint8)), sp.csc_matrix(np.array(d['HZ'], dtype=np.uint8))
    out = {}
    for side, H, P in (('Z', HX, mat(d['xbar'])), ('X', HZ, mat(d['zbar']))):
        res = []
        for j in range(P.shape[0]):
            r = milp(H, P, j, tl)
            res.append(r)
            print('n=%d %s-logical vs partner %d: weight %s status %d (%s) %.1fs' % (
                n, side, j, r['weight'], r['status'], r['message'][:40], r['seconds']), flush=True)
        ws = [r['weight'] for r in res if r['weight'] is not None]
        proven = all(r['status'] == 0 for r in res)
        out[side] = dict(min_weight=min(ws), all_proven_optimal=proven, runs=res)
        print('n=%d d_%s = %d (all optimal: %s)' % (n, side, min(ws), proven), flush=True)
    json.dump(out, open(os.path.join(HERE, 'code_distance_%d.json' % n), 'w'))


if __name__ == '__main__':
    main(int(sys.argv[1]), float(sys.argv[2]) if len(sys.argv) > 2 else 600.0)
