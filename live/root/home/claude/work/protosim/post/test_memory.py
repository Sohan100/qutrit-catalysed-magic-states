"""Test: the mirror decoders reproduce known numbers on a pure qubit memory (spec deliverable 5, agent G1).

Surface code d=5 (qubit version of thresh, gadgets/outer.py), Z memory: R on the data, d noisy rounds of all
checks, one noiseless ideal round (as in every protocol), SD6 at p.  Three estimates of the logical error:
  (1) engine direct mode + post/mirror.py X-sector mirror + pymatching (the production path),
  (2) stim sampling of the same mirror circuit + the same pymatching (must agree with (1)),
  (3) stim's generated rotated_memory_z circuit at the same d, rounds and p (reference magnitude; its noise
      placement differs slightly: SD6-like with idle noise only on data between rounds).
Run:  python3 post/test_memory.py [shots] [p]
"""
import json
import os
import subprocess
import sys
import time

import numpy as np
import stim

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
sys.path.insert(0, ROOT)

from core.ir import Circuit, NoiseModel  # noqa: E402
from gadgets import outer as O  # noqa: E402
from post.mirror import build_mirror  # noqa: E402
from post.analyze import load_shots, det_matrix  # noqa: E402

OUT = os.path.join(HERE, 'tests_out')


def memory_pir(d=5, p=1e-3, noise='SD6', path=None):
    c = Circuit()
    code = O.surface_code(d)
    oc = O.alloc(c, code)
    tr = O.DetTracker(c)
    t = 0
    zc = O.zchecks_of(oc, 'full')
    xc = O.xchecks_of(oc, masks=False)
    for rnd in range(d + 1):
        nl = rnd == d
        zr, xr, t1 = O.emit_round(c, t, zchecks=zc, xchecks=xc, nslots=oc['sched']['nfull'], noiseless=nl,
                                  data_reset=('R', oc['data_ids']) if rnd == 0 else None)
        st = ('FINAL',) if nl else ('PASS',)
        for a, r in enumerate(zr):
            tr.update(('Z', a), r, ('PS', 'ZS') + st, mode='abs' if rnd == 0 else 'diff')
        for a, r in enumerate(xr):
            tr.update(('X', a), r, ('PS', 'XS') + st, mode='none' if rnd == 0 else 'diff')
        if nl:
            for tt in range(t, t1):
                c.noiseless_tick(tt)
        t = t1
    data = oc['data_ids']
    c.set_outer(dict(name=oc['name'], family='surface', n=oc['n'], HX=oc['HX'], HZ=oc['HZ'], xL=oc['xL'],
                     zL=oc['zL'], column=oc['column'], data_ids=data,
                     xbar=[data[q] for q in np.flatnonzero(oc['xL'])],
                     zbar=[data[q] for q in np.flatnonzero(oc['zL'])]))
    c.meta['protocol'] = dict(window_start=0, t_ref={'0': 0}, chains=tr.chains_json(), phases=[])
    path = path or os.path.join(OUT, 'mem_surface_d%d_%s_%g.pir' % (d, noise, p))
    os.makedirs(os.path.dirname(path), exist_ok=True)
    c.write(path, NoiseModel(noise, p))
    return path


def run(shots=200000, p=1e-3, d=5, seed=5):
    res = {}
    path = memory_pir(d, p)
    m = build_mirror(path, 'X')
    m.make_matching()
    # (1) engine
    outp = path[:-4] + '.shots.jsonl'
    t0 = time.time()
    agg = subprocess.run([os.path.join(ROOT, 'engine', 'protosim'), path, 'direct', 'shots=%d' % shots,
                          'seed=%d' % seed, 'out=' + outp], capture_output=True, text=True)
    sh = load_shots(outp)
    D = det_matrix(sh['det'], json.load(open(path[:-4] + '.meta.json'))['ndet'])
    outer = json.load(open(path[:-4] + '.outer.json'))
    zpos = [outer['data_ids'].index(q) for q in outer['zbar']]
    a0 = sh['fx'][:, zpos].sum(axis=1) % 2
    pred = m.decode(m.syndromes(D))
    fail = (a0 ^ pred).astype(bool)
    res['engine'] = dict(shots=sh['n'], fails=int(fail.sum()), P_L=float(fail.mean()), sec=time.time() - t0)
    # (2) stim on the mirror
    t0 = time.time()
    smp = m.circuit.compile_detector_sampler(seed=seed)
    det, obs = smp.sample(shots, separate_observables=True)
    pred2 = m.decoder.decode_batch(det.astype(np.uint8))[:, 0]
    fail2 = pred2 != obs[:, 0]
    res['stim_mirror'] = dict(shots=shots, fails=int(fail2.sum()), P_L=float(fail2.mean()), sec=time.time() - t0)
    # (3) stim generated
    g = stim.Circuit.generated('surface_code:rotated_memory_z', distance=d, rounds=d,
                               after_clifford_depolarization=p, before_round_data_depolarization=p,
                               before_measure_flip_probability=p, after_reset_flip_probability=p)
    import pymatching
    mg = pymatching.Matching.from_detector_error_model(g.detector_error_model(decompose_errors=True))
    det3, obs3 = g.compile_detector_sampler(seed=seed).sample(shots, separate_observables=True)
    fail3 = mg.decode_batch(det3)[:, 0] != obs3[:, 0]
    res['stim_generated'] = dict(shots=shots, fails=int(fail3.sum()), P_L=float(fail3.mean()))
    for k in res:
        P = res[k]['P_L']
        res[k]['err'] = float(np.sqrt(P * (1 - P) / res[k]['shots']))
        res[k]['per_round'] = float(1 - (1 - 2 * P) ** (1.0 / d)) / 2
    # (1) and (2) must agree within 4 sigma
    diff = abs(res['engine']['P_L'] - res['stim_mirror']['P_L'])
    sig = np.hypot(res['engine']['err'], res['stim_mirror']['err'])
    res['engine_vs_stim_mirror_sigma'] = float(diff / sig) if sig > 0 else 0.0
    res['pass'] = bool(diff <= 4 * sig + 1e-12)
    res['mirror_notes'] = {k: v for k, v in m.notes.items() if k != 'k_ref'}
    return res


if __name__ == '__main__':
    shots = int(sys.argv[1]) if len(sys.argv) > 1 else 200000
    p = float(sys.argv[2]) if len(sys.argv) > 2 else 1e-3
    r = run(shots, p)
    print(json.dumps(r, indent=1))
    os.makedirs(OUT, exist_ok=True)
    json.dump(r, open(os.path.join(OUT, 'test_memory_p%g.json' % p), 'w'), indent=1)
