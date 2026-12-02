"""Reviewer: rerun of the half-cancelled class (claim 2) with new seeds and every catalyst data qutrit, on the earlier
one-check-point-per-gate PIR and on the final PIR. X on qutrit j before its first gate-2 CC, X^-1 right after its last
gate-2 CC, through pass72's catalyst rule and joint GARI-NMS-8 (force72.Forcer, zero-rate twin under review/tmp).

    python halfcancel_check.py <pir> <q> <shots> <qutrits, comma separated>
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
from force72 import Forcer  # noqa: E402


def main():
    pir, q, shots = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
    js = [int(x) for x in sys.argv[4].split(',')]
    tag = os.path.basename(os.path.dirname(os.path.abspath(pir)))
    Fo = Forcer(pir, q, workdir=os.path.join(HERE, 'tmp', 'force_' + tag))
    tot = dict(sets=0, ok=0, wrong=0, half=0)
    for j in js:
        cc = [t for t, r, c in Fo.cc_ticks(j)]
        g1, g2 = cc[:len(cc) // 2], cc[len(cc) // 2:]
        b = None
        for t in range(g2[0] - 1, g1[-1], -1):
            L = Fo.noise_lines('TDEP1', t, j)
            if L:
                b = (L[0][0], L[0][1], 1, 0)
                break
        a = Fo.noise_lines('HDEP2', g2[-1], j)
        if b is None or not a:
            print('qutrit', j, 'no locations')
            continue
        a = (a[0][0], a[0][1], 0, 0, 2, 0)
        res = Fo.run([b, a], shots=shots, seed=31 + j, tag='hc')
        F = res.get('F', [])
        nhalf = sum(1 for f in F if abs(f - 0.5) < 1e-6)
        print('qutrit %2d: accepted %d of %d, wrong %d, F = 1/2 in %d' % (j, res['ok'], shots, res.get('wrong', 0),
                                                                          nhalf), flush=True)
        tot['sets'] += 1
        tot['ok'] += res['ok']
        tot['wrong'] += res.get('wrong', 0)
        tot['half'] += nhalf
    print('TOTAL', json.dumps(tot))


if __name__ == '__main__':
    main()
