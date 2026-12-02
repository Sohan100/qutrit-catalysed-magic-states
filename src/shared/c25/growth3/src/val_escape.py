"""Validation (a) of the growth (agent G3): the growth alone from a perfect patch against the v9 escape data, and unit
tests of the frame injection.

  1. Decoding model: the stim DEM of Growth.standalone_circuit(sector) equals the DEM of the v9 escape PIR
     (runs/escape/esc_<R0>x<C0>_D15_r5_<basis>_<noise>_<p>.pir, post/pir2stim.py) mechanism by mechanism.
  2. Statistics: frames all zero, FlipSimulator sampling of the growth (sample.py), the v9 escape decoder (matching
     with the complementary gap, post/mirror._gap_dem / decode_gap on the same DEM); acceptance and failures per gap
     cut against runs/escape/mc_*.npz.
  3. Frame injection: S stabilizers leave every detector and observable unchanged; Xbar_S / Zbar_S flip only obs 0 /
     obs 1; a single X (Z) on S data flips exactly the first-round Z (X) detectors of the checks that contain it.

    python3 val_escape.py R0 C0 noise p shots seed
"""
import glob
import json
import math
import os
import sys
import time

import numpy as np
import pymatching

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import growth  # noqa: E402
import sample  # noqa: E402
from post.mirror import _gap_dem, decode_gap  # noqa: E402
from post.pir2stim import pir_to_stim  # noqa: E402

CUTS = [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 140]


class _M:
    def __init__(self, circ):
        self.circuit = circ
        self.notes = {}
        self.det_src = []

    def graphlike_dem(self):
        return self.circuit.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)


def gap_decoder(circ):
    m = _M(circ)
    dem, nd, nbad, pbad, T, tw = _gap_dem(m)
    m.gap_decoder = pymatching.Matching.from_detector_error_model(dem)
    m.gap_nd, m.gap_T, m.gap_twins = nd, T, {}
    m.nbad = nbad
    return m


def demset(c):
    dem = c.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    out = {}
    for inst in dem.flattened():
        if inst.type != 'error':
            continue
        dets = tuple(sorted(t.val for t in inst.targets_copy() if t.is_relative_detector_id()))
        obs = tuple(sorted(t.val for t in inst.targets_copy() if t.is_logical_observable_id()))
        p = inst.args_copy()[0]
        q = out.get((dets, obs), 0.0)
        out[(dets, obs)] = q + p - 2 * q * p
    return dem.num_detectors, out


def injection_tests(G, rng):
    """3. frame-injection unit tests; returns counts of violations."""
    R0, C0 = G.R0, G.C0
    nS = R0 * C0
    from gadgets import outer as O
    _, sp = O.surface_layout(R0, C0)
    HX = np.array([[1 if (q // C0, q % C0) in [tuple(x) for x in p['supp']] else 0 for q in range(nS)]
                   for p in sp if p['type'] == 'X'], dtype=np.uint8)
    HZ = np.array([[1 if (q // C0, q % C0) in [tuple(x) for x in p['supp']] else 0 for q in range(nS)]
                   for p in sp if p['type'] == 'Z'], dtype=np.uint8)
    G0 = growth.Growth(R0, C0, G.D, G.rounds, G.noise, G.p, zero_noise=True)
    S = 256
    viol = {}
    # stabilizer frames
    fx = (rng.integers(0, 2, size=(S, HX.shape[0])) @ HX) % 2      # X-type stabilizers: rows of HX
    fz = (rng.integers(0, 2, size=(S, HZ.shape[0])) @ HZ) % 2      # Z-type stabilizers: rows of HZ
    det, obs = sample.sample_growth(G0, fx.astype(np.uint8), fz.astype(np.uint8), 7)
    viol['stabilizer_frames'] = int(det.sum() + obs.sum())
    # logical frames: Xbar_S = X on row 0 (flips obs 0 = Zbar), Zbar_S = Z on column c0 (flips obs 1 = Xbar)
    xb = np.zeros(nS, dtype=np.uint8)
    xb[[c for c in range(C0)]] = 1
    zb = np.zeros(nS, dtype=np.uint8)
    zb[[r * C0 + G.c0 for r in range(R0)]] = 1
    a = rng.integers(0, 2, size=S)
    b = rng.integers(0, 2, size=S)
    fx2 = ((fx + np.outer(a, xb)) % 2).astype(np.uint8)
    fz2 = ((fz + np.outer(b, zb)) % 2).astype(np.uint8)
    det, obs = sample.sample_growth(G0, fx2, fz2, 8)
    viol['logical_frames_dets'] = int(det.sum())
    viol['logical_frames_obs'] = int((obs[:, 0] != a).sum() + (obs[:, 1] != b).sum())
    # single-qubit frames: expected first-round detectors = checks of the other type containing the qubit
    bad = 0
    for qq in range(nS):
        for P in ('X', 'Z'):
            fxq = np.zeros((1, nS), dtype=np.uint8)
            fzq = np.zeros((1, nS), dtype=np.uint8)
            (fxq if P == 'X' else fzq)[0, qq] = 1
            det, obs = sample.sample_growth(G0, fxq, fzq, 9, batch=256)
            fired = set(np.flatnonzero(det[0]).tolist())
            typ = 'Z' if P == 'X' else 'X'
            plist = G0.zplaq if typ == 'Z' else G0.xplaq
            rc = (qq // C0, qq % C0)
            want = set()
            for j, d in enumerate(G0.dets):
                if d['round'] != 0 or d['sector'] != ('X' if typ == 'Z' else 'Z'):
                    continue
                pl = plist[d['check']]
                if rc in [tuple(x) for x in pl['supp']]:
                    want.add(j)
            # checks of that type containing the qubit but without a first-round detector (random first value)
            # see the error only through later comparisons: the error is in place before round 0, so it changes
            # their (gauge) first value and nothing else
            if fired != want:
                bad += 1
            exp_obs = (1 if (P == 'X' and rc[1] == G.c0) else 0, 1 if (P == 'Z' and rc[0] == 0) else 0)
            if tuple(int(x) for x in obs[0]) != exp_obs:
                bad += 1
    viol['single_qubit_frames'] = bad
    return viol


def main():
    R0, C0, noise, p, shots, seed = (int(sys.argv[1]), int(sys.argv[2]), sys.argv[3], float(sys.argv[4]),
                                     int(sys.argv[5]), int(sys.argv[6]))
    G = growth.Growth(R0, C0, 15, 5, noise, p)
    res = dict(R0=R0, C0=C0, noise=noise, p=p, shots=shots, seed=seed, resources=G.resources())
    # 1. DEM identity
    res['dem_identity'] = {}
    for basis, sec in (('Z', 'X'), ('X', 'Z')):
        f = C.PROTOSIM + '/runs/escape/esc_%dx%d_D15_r5_%s_%s_%g.pir' % (R0, C0, basis, noise, p)
        if not os.path.exists(f):
            continue
        v9c, _ = pir_to_stim(f)
        mine, sel = G.standalone_circuit(sec)
        n1, d1 = demset(v9c)
        n2, d2 = demset(mine)
        keys = set(d1) | set(d2)
        maxrel = max(abs(d1.get(k, 0) - d2.get(k, 0)) / max(d1.get(k, 0), d2.get(k, 0)) for k in keys)
        res['dem_identity'][basis] = dict(ndet_v9=n1, ndet=n2, mech_v9=len(d1), mech=len(d2), max_rel_diff=maxrel)
    print('dem identity', res['dem_identity'], flush=True)
    # 3. injection tests
    res['injection'] = injection_tests(G, np.random.default_rng(seed))
    print('injection', res['injection'], flush=True)
    # 2. statistics
    t0 = time.time()
    z = np.zeros((shots, R0 * C0), dtype=np.uint8)
    det, obs = sample.sample_growth(G, z, z, seed)
    t1 = time.time()
    res['sample_seconds'] = t1 - t0
    res['stats'] = {}
    for basis, sec, k in (('Z', 'X', 0), ('X', 'Z', 1)):
        circ, sel = G.standalone_circuit(sec)
        m = gap_decoder(circ)
        pred, gap = decode_gap(m, det[:, sel])
        fail = pred != obs[:, k]
        rows = []
        v9f = sorted(glob.glob(C.PROTOSIM + '/runs/escape/mc_%dx%d_D15_r5_%s_%s_%g_s*.npz' % (R0, C0, basis, noise, p)))
        if v9f:
            g9 = np.concatenate([np.load(f)['gap'].astype(float) for f in v9f])
            f9 = np.concatenate([np.load(f)['fail'] for f in v9f])
        for c in CUTS:
            a = gap >= c
            row = dict(cut=c, acc=float(a.mean()), n_acc=int(a.sum()), n_fail=int((fail & a).sum()))
            if v9f:
                a9 = g9 >= c - 1e-4
                row.update(acc_v9=float(a9.mean()), n_v9=int(len(g9)), n_fail_v9=int((f9 & a9).sum()),
                           n_acc_v9=int(a9.sum()))
                # z-scores: acceptance (binomial) and failure rate among accepted (Poisson)
                pa = (a.sum() + a9.sum()) / (len(a) + len(a9))
                se = math.sqrt(max(pa * (1 - pa), 1e-300) * (1 / len(a) + 1 / len(a9)))
                row['z_acc'] = (row['acc'] - row['acc_v9']) / se if se > 0 else 0.0
                r1 = row['n_fail'] / max(row['n_acc'], 1)
                r2 = row['n_fail_v9'] / max(row['n_acc_v9'], 1)
                rp = (row['n_fail'] + row['n_fail_v9']) / max(row['n_acc'] + row['n_acc_v9'], 1)
                se2 = math.sqrt(max(rp, 1e-300) * (1 / max(row['n_acc'], 1) + 1 / max(row['n_acc_v9'], 1)))
                row['z_fail'] = (r1 - r2) / se2 if se2 > 0 else 0.0
            rows.append(row)
        res['stats'][basis] = dict(nbad=int(m.nbad), decode_seconds=time.time() - t1, rows=rows,
                                   fired_mean=float(det[:, sel].sum(axis=1).mean()))
        print('basis %s (sector %s): nbad %d' % (basis, sec, m.nbad), flush=True)
        for r in rows:
            print('  cut %3d  acc %.5f (v9 %.5f, z %+.2f)  fails %4d / %8d  (v9 %4d / %8d, z %+.2f)' % (
                r['cut'], r['acc'], r.get('acc_v9', float('nan')), r.get('z_acc', 0), r['n_fail'], r['n_acc'],
                r.get('n_fail_v9', -1), r.get('n_acc_v9', -1), r.get('z_fail', 0)), flush=True)
    os.makedirs(C.G3 + '/val', exist_ok=True)
    out = C.G3 + '/val/escape_%dx%d_%s_%g_s%d.json' % (R0, C0, noise, p, seed)
    json.dump(res, open(out, 'w'), indent=1)
    print('wrote', out, 'sample %.0fs' % res['sample_seconds'])


if __name__ == '__main__':
    main()
