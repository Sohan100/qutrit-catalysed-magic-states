"""Validation of the production pass decoder (post/bbpass.py, slice decoder with the local loop library) against exact
integer programming.  For a random sample of shots of a pass npz (minimum class weight <= W in both sectors, estimated
infidelity <= est_max), both observable classes of each sector are solved exactly (HiGHS, time limit per solve) and the
posterior is recomputed with both exact optima forced; reported: class-weight misses and the ratio of the two posteriors.

    python3 post/bbvalidate2.py <pir> <shots.jsonl> <pass.npz> <W> <est_max> <n> <tlimit> [seed] [lam_q]
"""
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from post.bbpass import BBPass  # noqa: E402


def pw_of(z):
    zmax = max(z)
    zmin = min(z)
    return float(np.exp(zmin - zmax) / (1 + np.exp(zmin - zmax)))


def main():
    pir, shots, npz = sys.argv[1], sys.argv[2], sys.argv[3]
    W, est_max, n, tl = float(sys.argv[4]), float(sys.argv[5]), int(sys.argv[6]), float(sys.argv[7])
    seed = int(sys.argv[8]) if len(sys.argv) > 8 else 1
    lam_q = float(sys.argv[9]) if len(sys.argv) > 9 else 3.4e-6
    sectors = sys.argv[10] if len(sys.argv) > 10 else 'XZ'
    z = np.load(npz)
    idx = z['idx']
    w0X = np.min(z['wX'], axis=1)
    w0Z = np.min(z['wZ'], axis=1)
    est = 0.75 * z['pwX'] + z['pwZ']
    sel = np.flatnonzero((w0X <= W) & (w0Z <= W) & (est <= est_max))
    rng = np.random.default_rng(seed)
    pick = rng.choice(sel, size=min(n, len(sel)), replace=False)
    print('eligible %d of %d; checking %d (W %.1f, est <= %.1e, %ds per solve)' % (len(sel), len(idx), len(pick), W,
                                                                                  est_max, tl), flush=True)
    P = BBPass(pir, lam_q=lam_q, verbose=False)
    A = P.A
    sh = A.load(shots)
    for s in sectors:
        d = A.dec[s]
        sd = P.sd[s]
        memo = {}
        h = d._model()
        h.setOptionValue('time_limit', tl)
        synd = A.syndromes(s, sh['D'][idx[pick]])[:, d.keep]
        cnt = {'CONFIRMED': 0, 'MISSED': 0, 'OPEN': 0}
        ratios = []
        for i in range(len(synd)):
            sy = synd[i]
            W_, Z_ = P.decode_sector(s, sy[None, :])
            ws, zs = W_[0], Z_[0]
            t0 = time.time()
            key = sy.tobytes()
            if key in memo:
                ex, sups, stat = memo[key]
            else:
                ex = []
                sups = []
                stat = []
                for c in (0, 1):
                    w, sup = d.best(sy, c)
                    ex.append(w)
                    sups.append(sup if sup is not None else np.zeros(0, dtype=np.int64))
                    st = h.modelStatusToString(h.getModelStatus())
                    stat.append((st, h.getInfo().mip_dual_bound))
                memo[key] = (ex, sups, stat)
            v = 'CONFIRMED'
            for c in (0, 1):
                if ex[c] < ws[c] - 1e-3:
                    v = 'MISSED'
                elif stat[c][0] != 'Optimal' and stat[c][1] < ws[c] - 1e-3 and v != 'MISSED':
                    v = 'OPEN'
            cnt[v] += 1
            w2, z2 = sd.decode_one(sy, np.concatenate(sups))
            r = pw_of(z2) / max(pw_of(zs), 1e-300)
            ratios.append(r)
            print('%s shot %d: slice %s exact %s -> %s; pw slice %.3g, pw forced-exact %.3g (ratio %.3g) (%.0fs)' % (
                s, int(idx[pick[i]]), np.round(ws, 3), np.round(ex, 3), v, pw_of(zs), pw_of(z2), r,
                time.time() - t0), flush=True)
        ratios = np.array(ratios)
        print('SECTOR %s: %s; pw ratio forced-exact/slice: mean %.3g median %.3g max %.3g' % (
            s, cnt, ratios.mean(), np.median(ratios), ratios.max()), flush=True)


if __name__ == '__main__':
    main()
