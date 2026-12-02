"""Validation of the round-sliced decoder against exact integer programming on accepted-type shots.

    python3 post/bbvalidate.py <pir> <shots.jsonl> <pass.npz> <W> <est_max> <n_per_sector> <tlimit> [seed]

Takes the shots of <pass.npz> (post/bbpass.py output) whose minimum class weight is at most W in both sectors and whose
estimated infidelity 0.75 pwX + pwZ is at most est_max, draws n_per_sector of them at random, solves both observable
classes of each sector exactly (HiGHS, time limit tlimit seconds per solve) and compares with the slice decoder's
class weights.  A shot is CONFIRMED when the exact optimum equals the slice weight in both classes (or the solver's dual
bound already reaches the slice weight), MISSED when the solver finds a lighter configuration than the slice decoder in
some class, OPEN otherwise.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from post.softbb import SoftBB  # noqa: E402


def main():
    pir, shots, npz = sys.argv[1], sys.argv[2], sys.argv[3]
    W, est_max, n, tl = float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), float(sys.argv[7])
    seed = int(sys.argv[8]) if len(sys.argv) > 8 else 1
    z = np.load(npz)
    idx = z['idx']
    w0X = np.min(z['wX'], axis=1)
    w0Z = np.min(z['wZ'], axis=1)
    est = 0.75 * z['pwX'] + z['pwZ']
    sel = np.flatnonzero((w0X <= W) & (w0Z <= W) & (est <= est_max))
    rng = np.random.default_rng(seed)
    pick = rng.choice(sel, size=min(n, len(sel)), replace=False)
    print('eligible %d of %d decoded shots; checking %d (W %.1f, est <= %.1e, %ds per solve)' % (
        len(sel), len(idx), len(pick), W, est_max, tl), flush=True)
    A = SoftBB(pir, lam_soft=3.4e-6)
    sh = A.load(shots)
    res = {'X': [], 'Z': []}
    for s in 'XZ':
        d = A.dec[s]
        h = d._model()
        h.setOptionValue('time_limit', tl)
        synd = A.syndromes(s, sh['D'][idx[pick]])[:, d.keep]
        Wsl = z['w' + s][pick]
        for i in range(len(pick)):
            row = []
            t0 = time.time()
            for c in (0, 1):
                w, sup = d.best(synd[i], c)
                st = h.modelStatusToString(h.getModelStatus())
                bound = h.getInfo().mip_dual_bound
                row.append((w, st, bound))
            dt = time.time() - t0
            verdict = 'CONFIRMED'
            for c in (0, 1):
                w, st, bound = row[c]
                ws = Wsl[i, c]
                if w < ws - 1e-6:
                    verdict = 'MISSED'
                    break
                if st != 'Optimal' and bound < ws - 1e-6:
                    verdict = 'OPEN'
            res[s].append(verdict)
            print('%s shot %d: slice %s exact %s status %s %s -> %s (%.0fs)' % (
                s, int(idx[pick[i]]), np.round(Wsl[i], 3), np.round([row[0][0], row[1][0]], 3), row[0][1],
                row[1][1], verdict, dt), flush=True)
        cnt = {v: res[s].count(v) for v in ('CONFIRMED', 'MISSED', 'OPEN')}
        print('SECTOR %s: %s' % (s, cnt), flush=True)


if __name__ == '__main__':
    main()
