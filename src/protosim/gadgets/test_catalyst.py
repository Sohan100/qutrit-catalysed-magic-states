"""Tests of the catalyst gadgets with G2's own frame simulator (g2sim), independent of agent E's engine.

    python3 test_catalyst.py zero [kinds]          noiseless runs with reset-gauge randomisation
    python3 test_catalyst.py single [kinds]        exhaustive single faults in one EC round, both modes
    python3 test_catalyst.py memory KIND p R1,R2 shots [ctick=0|1]   memory: prepare, R rounds, final check

Default kinds: golay_steane qr19_steane colour7_steane qsurf:3:3 qsurf:5:3 qsurf:5:5 qsurf:7:3.
"""
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, '..', 'codes'))
from catalyst import Catalyst  # noqa: E402
from g2sim import MockCircuit, FrameSim, channel_paulis  # noqa: E402
from luts import LUT  # noqa: E402

KINDS = ['golay_steane', 'qr19_steane', 'colour7_steane', 'qsurf:3:3', 'qsurf:5:3', 'qsurf:5:5', 'qsurf:7:3']


SCRATCH = os.environ.get('G2_SCRATCH', '/tmp/claude-0/-home-claude/5d063fb2-3ace-5c90-bf71-ce40a5a1883a/scratchpad/pir')


def build(kind, mode, R=1, shift=False, model='SD6', p=1e-3, backend='mock', **opts):
    """prepare, R EC rounds (a shift after the first if shift), final check. Returns (prog, cat, marks).
    backend 'mock': G2's MockCircuit (SD6 or no noise); 'E': agent E's core.ir builder, written to PIR
    (SD6, SI1000 or NONE) and read back with pirsim."""
    if backend == 'mock':
        c = MockCircuit()
    else:
        sys.path.insert(0, os.path.join(HERE, '..'))
        from core.ir import Circuit
        c = Circuit()
    cat = Catalyst(c, kind, mode, model if model in ('SD6', 'SI1000') else 'SD6', **opts)
    if backend == 'E':
        # the engine needs >= 1 branch bit with a catalyst: a dummy one-qubit outer code, live at tick 0 only
        q = c.qubit('dummy')
        c.set_branches(1)
        c.branch_qubit(0, q)
        c.set_outer(dict(data_ids=[q]))      # no xbar/zbar: the engine computes no output fidelity
        c.op(0, 'R', [q], noiseless=True)
    marks = {}
    t = cat.prepare(0)
    marks['prep'] = (0, t)
    rounds = []
    for r in range(R):
        t0 = t
        t = cat.ec_round(t)
        rounds.append((t0, t))
        if shift and r == 0:
            t = cat.shift(t)
    marks['rounds'] = rounds
    tf = t
    t = cat.final_check(t)
    marks['final'] = (tf, t)
    if backend == 'mock':
        prog = c.compile(model, p)
        prog.final_recs = [prog.R(r) for r in cat.final['records']]
    else:
        from core.ir import NoiseModel
        from pirsim import read_program
        os.makedirs(SCRATCH, exist_ok=True)
        path = os.path.join(SCRATCH, 'g2_%s_%s_%s%s_R%d_%d.pir' % (kind.replace(':', ''), mode, model,
                                                                     'm' if os.environ.get('G2_MERGE') == '1' else '', R, os.getpid()))
        kw = {}
        if model == 'SI1000' and os.environ.get('G2_MERGE', '0') == '1':
            kw['merge_1q'] = True
        c.write(path, NoiseModel(model if model in ('SD6', 'SI1000') else 'NONE', p, **kw))
        prog = read_program(path)
        prog.path = path
    return prog, cat, marks


def final_logicals(cat, out, prog):
    """(lambda_frame (0 = no Z-type logical error), X-type logical flag, final syndrome nonzero) per shot."""
    recs = np.array(prog.final_recs)
    m = out['records'][:, recs].astype(np.int64)
    sZ = (m @ cat.HX.T) % 3
    lutZ = LUT(cat.lutZ)
    lutX = LUT(cat.lutX)
    mc = (m + lutZ.corrections(sZ)) % 3
    lam = (mc @ cat.xL) % 3
    x = out['x'][:, np.array(cat.data)].astype(np.int64)
    if getattr(prog, 'final_op', 'TMX') == 'TM':
        # compiled TMX = TFI then TM: the frame before the TFI has x0 = -z (TFI maps (x, z) to (z, -x))
        x = (-out['z'][:, np.array(cat.data)].astype(np.int64)) % 3
    sX = (x @ cat.HZ.T) % 3
    xc = (x + lutX.corrections(sX)) % 3
    xlog = (xc @ cat.zL) % 3
    return lam, xlog, sZ.any(axis=1), sX.any(axis=1)


def test_zero(kinds, shots=64, backend='mock', model='none'):
    res = {}
    for kind in kinds:
        for mode in ('correct', 'detect'):
            for shift in (False, True):
                prog, cat, marks = build(kind, mode, R=3, shift=shift, model=model, p=0.0, backend=backend)
                out = FrameSim(prog).run(shots, gauge=True, seed=7)
                lam, xlog, sz, sx = final_logicals(cat, out, prog)
                ndet = int(out['dets'].any(axis=1).sum())
                ok = (ndet == 0 and not out['flagged'].any() and not lam.any() and not sz.any()
                      and (out['attempts'] <= 1).all())
                key = '%s %s shift=%s' % (kind, mode, shift)
                res[key] = dict(ok=bool(ok), detectors=len(prog.dets), shots_with_fired_detector=ndet,
                                lambda_nonzero=int((lam != 0).sum()),
                                final_syndrome_nonzero=int(sz.sum()), attempts_max=int(out['attempts'].max(initial=0)),
                                records=prog.nrec, locations=len(prog.locations))
                print(key, res[key], flush=True)
                # mutation: a detector that must NOT be deterministic (the first-cycle Z check of a qsurf
                # preparation, or one raw TM record of a Steane A block) fires in the gauge run
    return res


def mutation_check():
    """Sanity of the gauge method: a non-deterministic record used as a detector must fire."""
    out = {}
    for kind in ('golay_steane', 'qsurf:3:3'):
        c = MockCircuit()
        cat = Catalyst(c, kind, 'detect', 'SD6')
        t = cat.prepare(0)
        t = cat.ec_round(t)
        t = cat.final_check(t)
        # pick a record that is random in the real circuit: the first final TMX record (single qutrit)
        c.detector([(1, cat.final['records'][0])], kind='T', tags=('MUT',))
        prog = c.compile('none', 0.0)
        o = FrameSim(prog).run(64, gauge=True, seed=3)
        out[kind] = float(o['dets'][:, -1].astype(bool).mean())
        print('mutation', kind, 'random single-record detector fires in fraction', out[kind])
    return out


def round_locations(prog, marks, r=0):
    """Indices of fault locations inside EC round r (main ticks of the round and its offline factories)."""
    t0, t1 = marks['rounds'][r]
    idx = []
    for li, (where, ch, tg) in enumerate(prog.locations):
        st = prog.steps[where[1]]
        tick = st[1]['tick'] if st[0] == 'offline' else st[1]
        if t0 <= tick < t1:
            idx.append(li)
    return idx


def test_single(kinds, batch=20000, backend='mock', model='SD6', modes=('detect', 'correct'), **opts):
    res = {}
    for kind in kinds:
        for mode in modes:
            prog, cat, marks = build(kind, mode, R=3, model=model, p=1e-3, backend=backend, **opts)
            locs = round_locations(prog, marks, 1)
            faults = [(li, pa) for li in locs for pa in channel_paulis(prog.locations[li][1])]
            sim = FrameSim(prog)
            ps_ids = np.array([k for k, d in enumerate(prog.dets) if 'PS' in d['tags']], dtype=np.int64)
            round_ids = np.array([k for k, d in enumerate(prog.dets) if 'PASS' in d['tags']], dtype=np.int64)
            tot = dict(faults=len(faults), locations=len(locs), detected_in_round=0, detected_later=0,
                       undetected_harmless=0, logical_Z=0, logical_X=0, bad=0, max_residual_weight_X=0,
                       max_residual_weight_Z=0, residual_nonzero=0, rejected_in_factory=0)
            for s in range(0, len(faults), batch):
                fb = faults[s:s + batch]
                out = sim.run(0, gauge=False, seed=11 + s, faults=fb)
                lam, xlog, sz, sx = final_logicals(cat, out, prog)
                fired_round = out['dets'][:, round_ids].any(axis=1) if len(round_ids) else np.zeros(len(fb), bool)
                fired_any = out['dets'][:, ps_ids].any(axis=1) if len(ps_ids) else np.zeros(len(fb), bool)
                logical = (lam != 0) | (xlog != 0)
                tot['rejected_in_factory'] += int((out['attempts'] > 1).any(axis=1).sum())
                # residual weights after the round: decode the final frame
                x = out['x'][:, np.array(cat.data)].astype(np.int64)
                if getattr(prog, 'final_op', 'TMX') == 'TM':
                    x = (-out['z'][:, np.array(cat.data)].astype(np.int64)) % 3
                recs = np.array(prog.final_recs)
                m = out['records'][:, recs].astype(np.int64)
                wx = (LUT(cat.lutX).corrections((x @ cat.HZ.T) % 3) != 0).sum(axis=1)
                wz = (LUT(cat.lutZ).corrections((m @ cat.HX.T) % 3) != 0).sum(axis=1)
                if mode == 'detect':
                    tot['detected_in_round'] += int(fired_round.sum())
                    tot['detected_later'] += int((~fired_round & fired_any).sum())
                    und = ~fired_any
                    tot['undetected_harmless'] += int((und & ~logical).sum())
                    tot['logical_Z'] += int((und & (lam != 0)).sum())
                    tot['logical_X'] += int((und & (xlog != 0)).sum())
                    tot['bad'] += int((und & logical).sum())
                    tot['residual_nonzero'] += int((und & ((wx > 0) | (wz > 0))).sum())
                    tot['max_residual_weight_X'] = max(tot['max_residual_weight_X'], int(wx[und].max(initial=0)))
                    tot['max_residual_weight_Z'] = max(tot['max_residual_weight_Z'], int(wz[und].max(initial=0)))
                else:
                    tot['logical_Z'] += int((lam != 0).sum())
                    tot['logical_X'] += int((xlog != 0).sum())
                    tot['bad'] += int(logical.sum())
                    tot['residual_nonzero'] += int(((wx > 0) | (wz > 0)).sum())
                    tot['max_residual_weight_X'] = max(tot['max_residual_weight_X'], int(wx.max(initial=0)))
                    tot['max_residual_weight_Z'] = max(tot['max_residual_weight_Z'], int(wz.max(initial=0)))
            key = '%s %s' % (kind, mode)
            res[key] = tot
            print(key, tot, flush=True)
    return res


def eps_from_P(P, R):
    """Qutrit per-round formula of thresh Sec. 5."""
    P = min(P, 0.6666)
    return 2.0 / 3.0 * (1.0 - (1.0 - 1.5 * P) ** (1.0 / R))


def test_memory(kind, p, Rs, shots, ctick=False, mode='correct', seed=1, batch=4000, maxsec=600,
                backend='mock', model='SD6'):
    """prepare, R EC rounds, final check (all noisy, SD6). X-type failure: final data frame decoded with the
    X lookup table (ideal decoding); Z-type failure: lambda from the final TMX string after the Z lookup.
    Returns failure counts per R; eps per round from the slope between the two R values."""
    out = {}
    for R in Rs:
        prog, cat, marks = build(kind, mode, R=R, model=model, p=p, correction_tick=ctick, backend=backend)
        sim = FrameSim(prog)
        fx = fz = n = 0
        nacc = fxa = fza = 0
        acc_att = []
        ps_ids = np.array([k for k, d in enumerate(prog.dets) if 'PS' in d['tags']], dtype=np.int64)
        t0 = time.time()
        k = 0
        while n < shots and time.time() - t0 < maxsec:
            o = sim.run(batch, gauge=False, seed=seed * 1000003 + k)
            k += 1
            lam, xlog, sz, sx = final_logicals(cat, o, prog)
            fz += int((lam != 0).sum())
            fx += int((xlog != 0).sum())
            acc = ~o['dets'][:, ps_ids].any(axis=1) if len(ps_ids) else np.ones(batch, dtype=bool)
            nacc += int(acc.sum())
            fza += int(((lam != 0) & acc).sum())
            fxa += int(((xlog != 0) & acc).sum())
            n += batch
            acc_att.append(o['attempts'].mean(axis=0) if o['attempts'].shape[1] else np.zeros(0))
        att = np.mean(acc_att, axis=0)
        kinds = [k for t, k in sorted(cat.factory_log, key=lambda e: e[0])] if cat.family == 'steane' else []
        kinds = np.array(kinds)
        out[R] = dict(shots=n, fail_X=fx, fail_Z=fz, accepted=nacc, fail_X_acc=fxa, fail_Z_acc=fza,
                      seconds=time.time() - t0,
                      mean_attempts_plus=float(att[kinds == 'plus'].mean()) if len(att) else None,
                      mean_attempts_zero=float(att[kinds == 'zero'].mean()) if len(att) else None)
        print(kind, 'p=%g R=%d' % (p, R), out[R], flush=True)
    return out


if __name__ == '__main__':
    cmd = sys.argv[1] if len(sys.argv) > 1 else 'zero'
    backend = os.environ.get('G2_BACKEND', 'mock')
    nmodel = os.environ.get('G2_MODEL', 'SD6')
    if cmd == 'zero':
        kinds = sys.argv[2:] or KINDS
        r = test_zero(kinds, backend=backend, model='none' if backend == 'mock' else 'NONE')
        mutation_check()
        print('ALL OK' if all(v['ok'] for v in r.values()) else 'FAILURES')
    elif cmd == 'single':
        kinds = sys.argv[2:] or KINDS
        test_single(kinds, backend=backend, model=nmodel)
    elif cmd == 'memory':
        kind, p, Rs, shots = sys.argv[2], float(sys.argv[3]), [int(v) for v in sys.argv[4].split(',')], int(sys.argv[5])
        ctick = len(sys.argv) > 6 and sys.argv[6].endswith('1')
        test_memory(kind, p, Rs, shots, ctick=ctick)
