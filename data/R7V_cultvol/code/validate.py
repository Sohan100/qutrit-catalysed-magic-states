"""Validation of the volume accounting (agent R7V).

    python validate.py <d1> <noise> <p> <seed> [n_proved_check] [n_trace]

(b) proved stops: re-simulate a sample of 'proved' attempts with 3 Born seeds each, the stop record must match.
(c) simulated attempts: first random record <= stop <= first certain record.
(d) hand traces: an independent tick and liveness count from the stim circuit of the stream (T removed, a T only
    acts on a qubit that is live anyway), independent detector parsing and a slow first-firing search, for attempts
    of every category; the volume sum must equal the VolMap value.
"""
import os
import sys
import json

_HERE = os.path.dirname(os.path.abspath(__file__))
SRC = next(c for c in (os.environ.get('CULT_SRC'), os.path.join(_HERE, '..', '..', 'R5C_campaign', 'cult', 'cult', 'src'),
                       '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/cult_exact/src') if c and os.path.exists(os.path.join(c, 'pipeline.py')))
sys.path.insert(0, SRC)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import stim
from circuits import stream_to_circuit
from pipeline import extract_columns
from cultvol import CultExactVol
from volmap import VolMap, stage_record_counts


def indep_tables(circ):
    """Tick of every record, last record of every detector, live qubits per tick: written from scratch."""
    tick = 0
    nrec = 0
    rec_tick = []
    det_last = []
    ev = {}
    for inst in circ.flattened():
        n = inst.name
        if n == 'TICK':
            tick += 1
            continue
        if n == 'DETECTOR':
            ts = [nrec + t.value for t in inst.targets_copy()]
            det_last.append(max(ts) if ts else -1)
            continue
        if n in ('QUBIT_COORDS', 'OBSERVABLE_INCLUDE', 'SHIFT_COORDS'):
            continue
        g = stim.gate_data(n)
        if g.is_noisy_gate and not g.produces_measurements:
            continue
        kind = 'm' if g.produces_measurements else ('r' if g.is_reset else 'g')
        for t in inst.targets_copy():
            if t.is_combiner:
                continue
            ev.setdefault(t.value, []).append((tick, kind))
        if g.produces_measurements:
            k = len(inst.target_groups())
            rec_tick += [tick] * k
            nrec += k
    nt = tick + 1
    live = np.zeros(nt, dtype=np.int64)
    for q, lst in ev.items():
        lst.sort(key=lambda e: (e[0], 0 if e[1] == 'r' else 1))
        for j, (t, k) in enumerate(lst):
            if j + 1 < len(lst):
                t2, k2 = lst[j + 1]
                # ticks strictly between this event and the next one
                dead_gap = (k == 'm' and k2 == 'r')
                if not dead_gap:
                    live[t + 1:t2] += 1
        ticks_q = sorted(set(t for t, _ in lst))
        for t in ticks_q:
            live[t] += 1
    return np.array(rec_tick), np.array(det_last), live


def main():
    d1, noise, p, seed = int(sys.argv[1]), sys.argv[2], float(sys.argv[3]), int(sys.argv[4])
    n_check = int(sys.argv[5]) if len(sys.argv) > 5 else 200
    n_trace = int(sys.argv[6]) if len(sys.argv) > 6 else 3
    B = 16384 if d1 == 3 else 65536
    ce = CultExactVol('e2e', d1, noise, p, cult_mode='t_world')
    ni, nc, _ = stage_record_counts('e2e', d1)
    vm = VolMap(ce.fs.stream, noise, ce.prog.nrec, ce.ps_mask, ni, nc)
    nrec = ce.prog.nrec
    r = ce.sample_batch(B, seed=seed, per_attempt=True)
    stop, cat = r['stop'], r['cat']
    out = dict(d1=d1, noise=noise, p=p, seed=seed, batch=B, cats={c: int((cat == k).sum()) for k, c in
                                                                    enumerate(('tau0', 'exact', 'proved', 'sim'))})
    # (b) proved stops against fresh exact runs
    rng = np.random.default_rng(seed)
    proved_shots = np.nonzero(cat == 2)[0]
    pick = rng.choice(proved_shots, size=min(n_check, len(proved_shots)), replace=False) if len(proved_shots) else []
    bad_b = 0
    # rebuild taus and fdet of the picked shots from a second identical frame batch
    sim = stim.FlipSimulator(batch_size=B, disable_stabilizer_randomization=True, num_qubits=ce.n, seed=seed)
    nbytes = (B + 7) // 8
    tau_p = np.zeros((ce.nT, nbytes), dtype=np.uint8)
    for i, seg in enumerate(ce.fs.segs):
        sim.do(seg)
        if i < len(ce.fs.layers):
            xs = sim.to_numpy(output_xs=True, bit_packed=True)[0]
            locs = ce.fs.layers[i]
            tau_p[locs] = xs[ce.fs.T_qubit[locs]]
    dets_p = sim.get_detector_flips(bit_packed=True)
    obs_p = sim.get_observable_flips(bit_packed=True)
    if ce.n_fb:
        ad = np.nonzero(ce.adaptive)[0]
        tau_p[ad] ^= obs_p[3 + ce.fb_index[ad]]
    for s in pick:
        s = int(s)
        tf = extract_columns(tau_p, np.array([s], dtype=np.int64), ce.nT)[0].astype(bool)
        fd = extract_columns(dets_p, np.array([s], dtype=np.int64), ce.N)[0].astype(np.int64)
        for k in range(3):
            st, rec, b, km, prob = ce.run_exact_vol(tf, fd, seed=int(rng.integers(1, 2 ** 31 - 1)))
            sr, _ = ce._stop_from_run(st, rec, prob, fd)
            if st == 1 or sr != stop[s]:
                bad_b += 1
    out['proved_checked'] = len(pick)
    out['proved_runs'] = 3 * len(pick)
    out['proved_mismatch'] = bad_b
    # (c) simulated attempts lie between the first random and the first certain record
    if 'dbg' in r:
        d = r['dbg']
        simk = ~d['proved']
        ss = stop[d['rej_shot'][simk]]
        out['sim_n'] = int(simk.sum())
        out['sim_below_first_random'] = int(np.sum(ss < d['fr'][simk]))
        out['sim_above_first_certain'] = int(np.sum(ss > d['fc'][simk]))
        out['sim_stop_eq_first_random'] = int(np.sum(ss == d['fr'][simk]))
    # (d) hand traces with independent tables
    circ = stream_to_circuit(ce.fs.stream, t_mode='identity')
    rt, dl, live = indep_tables(circ)
    assert len(rt) == nrec
    out['indep_live_equal'] = bool(np.array_equal(live[:vm.nticks], vm.live))
    out['indep_rec_tick_equal'] = bool(np.array_equal(rt, vm.rec_tick[:nrec]))
    out['live_max_diff'] = int(np.max(np.abs(live[:vm.nticks] - vm.live)))
    ps = np.nonzero(ce.ps_mask)[0]
    traces = []
    for c in range(4):
        shots = np.nonzero(cat == c)[0]
        rej_s = shots[stop[shots] < nrec]
        acc_s = shots[stop[shots] == nrec]
        # distinct stop records first, then one attempt that runs to the end
        _, first_idx = np.unique(stop[rej_s], return_index=True)
        chosen = list(rej_s[np.sort(first_idx)][:n_trace]) + list(acc_s[:1])
        for s in chosen:
            s = int(s)
            sr = int(stop[s])
            # independent first firing for tau-empty attempts: slow loop over all postselected detectors
            if c == 0:
                fired = [d for d in ps if (dets_p[d, s >> 3] >> (s & 7)) & 1]
                sr2 = min([int(dl[d]) for d in fired], default=nrec)
                assert sr2 == sr, (s, sr, sr2)
            tk = int(min(rt[sr], vm.t_end)) if sr < nrec else vm.t_end
            v_ind = int(live[:tk + 1].sum())
            traces.append(dict(shot=s, cat=c, stop_rec=sr, stop_tick=tk, qubit_ticks_indep=v_ind,
                               qubit_ticks_volmap=int(vm.qt_total[sr]), qudit_rounds=v_ind / vm.tpr,
                               gsj_cost=int(vm.gsj_cost[sr])))
    out['traces'] = traces
    out['trace_mismatch'] = sum(t['qubit_ticks_indep'] != t['qubit_ticks_volmap'] for t in traces)
    print(json.dumps(out))


if __name__ == '__main__':
    main()
