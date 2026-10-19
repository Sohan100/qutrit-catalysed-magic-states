"""Volume bookkeeping of GSJ's end-to-end cultivation circuit as the exact-T sampler runs it (agent R7V).

Everything here comes from the T-world stream of circuits.build_stream (the noisy stream the frame sampler runs, with
the T gates as 'T' items), so no number depends on a Clifford stand-in for T.

Our units (qudit-rounds, as the designs: E_protocol/code/vol.py, c25/handoff/src/passvol.py, growth3 resources):
  every live qubit in every compiled tick, divided by the ticks per round of the noise model (11 SI1000, 6 uniform).
  Liveness per qubit follows protosim's core/ir.py liveness(): a qubit is live from its first event (reset, gate or
  measurement) to its last one, except between a measurement and a later reset.  An attempt counts ticks 0..t_stop
  inclusive, t_stop = tick of the last record of its first firing postselected detector, or t_end for an attempt
  that no postselected detector rejects.  t_end = tick of the last noisy measurement (the ideal MPP readout and the
  pointless single-qubit gates after the last measurement are left out, like the ideal final round of our pass and
  the ideal readout of our growth).
GSJ's units (cultiv/_stats_util.compute_expected_injection_growth_volume): a new layer starts at the first unitary
  gate after a reset or measurement, a qubit counts in every layer from its first use on, a detector's time is the
  layer count when its DETECTOR line appears, and an attempt rejected by a postselected detector of time L pays
  layers 1..L-1.  We apply that rule to each sampled attempt instead of GSJ's model of the survival per layer.
"""
import collections

import numpy as np
import stim

ANNOT = ('DETECTOR', 'OBSERVABLE_INCLUDE', 'QUBIT_COORDS', 'SHIFT_COORDS', 'TICK')
NOISE = ('DEPOLARIZE1', 'DEPOLARIZE2', 'X_ERROR', 'Y_ERROR', 'Z_ERROR', 'PAULI_CHANNEL_1', 'PAULI_CHANNEL_2')
TPR = {'SI1000': 11.0, 'uniform': 6.0}


def _targets(inst):
    return [t.value for t in inst.targets_copy() if not t.is_combiner and not t.is_measurement_record_target
            and not t.is_sweep_bit_target]


def walk_stream(stream):
    """Per instruction of the stream: tick, kind ('meas', 'reset', 'gate'), qubits, records.  Returns a dict."""
    tick = 0
    rec = 0
    ndet = 0
    events = collections.defaultdict(list)     # qubit -> list of (tick, kind)
    rec_tick = []
    rec_mpp = []
    det_lastrec = []
    det_ps = []
    det_time_gsj = []
    # GSJ layer bookkeeping
    num_layers = 0
    saw_diss = False
    layer_qubits = collections.defaultdict(set)
    tick_has_noisy_meas = collections.defaultdict(bool)
    ticks_with_T = set()
    for it in stream:
        if it[0] == 'T':
            q = it[2]
            events[q].append((tick, 'gate'))
            num_layers += saw_diss
            saw_diss = False
            layer_qubits[num_layers].add(q)
            ticks_with_T.add(tick)
            continue
        if it[0] != 'op':
            continue
        inst = it[1]
        n = inst.name
        if n == 'TICK':
            tick += 1
            continue
        if n == 'DETECTOR':
            recs = [rec + t.value for t in inst.targets_copy()]
            c = inst.gate_args_copy()
            det_lastrec.append(max(recs) if recs else -1)
            det_ps.append(len(c) < 4 or c[-1] == -9)
            det_time_gsj.append(num_layers)
            ndet += 1
            continue
        if n in ANNOT or n in NOISE:
            continue
        gd = stim.gate_data(n)
        qs = _targets(inst)
        if gd.produces_measurements or gd.is_reset:
            kind = 'meas' if gd.produces_measurements else 'reset'
            for q in qs:
                events[q].append((tick, kind))
            saw_diss = True
            for q in qs:
                layer_qubits[num_layers].add(q)
            if gd.produces_measurements:
                k = len(inst.target_groups())
                rec_tick += [tick] * k
                rec_mpp += [n == 'MPP'] * k
                rec += k
                if n != 'MPP':
                    tick_has_noisy_meas[tick] = True
        elif gd.is_unitary:
            for q in qs:
                events[q].append((tick, 'gate'))
            num_layers += saw_diss
            saw_diss = False
            for q in qs:
                layer_qubits[num_layers].add(q)
        else:
            raise NotImplementedError(str(inst))
    return dict(nticks=tick + 1, events=events, rec_tick=np.array(rec_tick, dtype=np.int64),
                rec_mpp=np.array(rec_mpp, dtype=bool), det_lastrec=np.array(det_lastrec, dtype=np.int64),
                det_ps=np.array(det_ps, dtype=bool), det_time_gsj=np.array(det_time_gsj, dtype=np.int64),
                num_layers=num_layers, layer_qubits=layer_qubits, noisy_meas_ticks=sorted(tick_has_noisy_meas),
                ticks_with_T=sorted(ticks_with_T), nrec=rec)


def liveness(events, nticks):
    """protosim core/ir.py liveness rule.  Returns live count per tick (int64 array) and the interval dict."""
    live = np.zeros(nticks + 1, dtype=np.int64)
    ivs = {}
    for q, lst in events.items():
        lst = sorted(lst, key=lambda e: (e[0], 0 if e[1] == 'reset' else 1))
        out = []
        start = lst[0][0]
        prev_i, prev_k = lst[0]
        for (i, k) in lst[1:]:
            if prev_k == 'meas' and k == 'reset' and i > prev_i:
                out.append((start, prev_i))
                start = i
            prev_i, prev_k = i, k
        out.append((start, prev_i))
        ivs[q] = out
        for a, b in out:
            live[a] += 1
            live[b + 1] -= 1
    return np.cumsum(live)[:nticks], ivs


class VolMap:
    """Volume tables for one (d1, noise) stream.  nrec = number of program records (frame tail excluded)."""

    def __init__(self, stream, noise, nrec, ps_mask, n_inj_rec, n_cult_rec):
        w = walk_stream(stream)
        self.w = w
        assert w['nrec'] == nrec, (w['nrec'], nrec)
        self.noise = noise
        self.tpr = TPR[noise]
        self.nticks = w['nticks']
        self.live, self.intervals = liveness(w['events'], self.nticks)
        self.rec_tick = w['rec_tick']
        # end of the noisy part: last tick with a noisy (non-MPP) measurement
        self.t_end = int(max(w['noisy_meas_ticks']))
        assert not w['rec_mpp'][~(self.rec_tick > self.t_end)].any(), 'MPP record inside the noisy part'
        self.cum = np.concatenate([[0], np.cumsum(self.live)]).astype(np.int64)   # cum[t] = live over ticks < t
        # postselected detectors
        assert len(ps_mask) == len(w['det_ps'])
        self.ps_coord = w['det_ps']        # GSJ's coordinate rule (-9), the set of GSJ's volume model
        self.ps_idx = np.nonzero(ps_mask)[0]
        self.ps_lastrec = w['det_lastrec'][self.ps_idx]
        # stage boundaries (inclusive end ticks)
        self.n_inj_rec, self.n_cult_rec = n_inj_rec, n_cult_rec
        self.t_inj = int(self.rec_tick[n_inj_rec - 1])
        self.t_cult = int(self.rec_tick[n_inj_rec + n_cult_rec - 1])
        assert self.t_inj < self.t_cult < self.t_end
        assert self.rec_tick[n_inj_rec] > self.t_inj and self.rec_tick[n_inj_rec + n_cult_rec] > self.t_cult
        # stop tick per record (END = nrec)
        self.nrec = nrec
        stop_tick = np.minimum(self.rec_tick[:nrec], self.t_end)
        self.stop_tick = np.concatenate([stop_tick, [self.t_end]]).astype(np.int64)
        # our volume (qubit-ticks) per stop record, total and per stage
        T = self.stop_tick + 1                                    # ticks counted: 0 .. stop inclusive
        self.qt_total = self.cum[T]
        a1, a2 = self.t_inj + 1, self.t_cult + 1
        self.qt_inj = self.cum[np.minimum(T, a1)]
        self.qt_cult = self.cum[np.minimum(T, a2)] - self.cum[np.minimum(T, a1)]
        self.qt_esc = self.cum[T] - self.cum[np.minimum(T, a2)]
        assert np.array_equal(self.qt_inj + self.qt_cult + self.qt_esc, self.qt_total)
        # GSJ convention: layer of the first firing postselected detector per record
        lq = w['layer_qubits']
        nl = w['num_layers']
        cumq = set()
        layer_size = np.zeros(nl + 1, dtype=np.int64)
        for l in range(0, nl + 1):
            cumq |= lq.get(l, set())
            layer_size[l] = len(cumq)
        self.gsj_layer_size = layer_size
        self.gsj_num_layers = nl
        # cost of an attempt rejected at a detector of time L: layers 1 .. L-1
        gcum = np.concatenate([[0], np.cumsum(layer_size[1:])])   # gcum[L] = sum of layers 1..L
        self.gsj_full = int(gcum[nl])
        # GSJ's model stops an attempt only at its coordinate-postselected (-9) detectors.  Our sampler also
        # postselects some escape detectors (GSJ's decoder does).  When those come after every -9 detector, an
        # attempt stopped by one of them passed every -9 detector, so in GSJ's units it pays the whole circuit.
        coord = self.ps_coord[self.ps_idx]
        rec_kind = np.zeros(nrec + 1, dtype=np.int64)          # 1 coord only, 2 decoder only, 3 mixed
        for c, r in zip(coord, self.ps_lastrec):
            rec_kind[r] |= (1 if c else 2)
        self.gsj_mixed_records = int(np.sum(rec_kind == 3))
        max_coord = int(self.ps_lastrec[coord].max())
        min_deconly = int(self.ps_lastrec[~coord].min()) if (~coord).any() else nrec
        self.gsj_order_ok = bool(max_coord < min_deconly and self.gsj_mixed_records == 0)
        assert self.gsj_order_ok, (max_coord, min_deconly, self.gsj_mixed_records)
        time_of_rec = np.full(nrec + 1, -1, dtype=np.int64)
        multi = 0
        for d, r, c in zip(self.ps_idx, self.ps_lastrec, coord):
            if not c:
                continue
            t = w['det_time_gsj'][d]
            if time_of_rec[r] >= 0 and time_of_rec[r] != t:
                multi += 1
                time_of_rec[r] = min(time_of_rec[r], t)
            elif time_of_rec[r] < 0:
                time_of_rec[r] = t
        self.gsj_multi_time = multi
        self.gsj_time_of_rec = time_of_rec
        gsj_cost = np.full(nrec + 1, self.gsj_full, dtype=np.int64)
        for r in range(nrec):
            if time_of_rec[r] >= 0:
                gsj_cost[r] = gcum[max(time_of_rec[r] - 1, 0)]
        self.gsj_cost = gsj_cost
        self.rec_kind = rec_kind
        # monotonicity of GSJ detector times in the last record (so record order = GSJ's time order)
        order = np.argsort(self.ps_lastrec[coord], kind='stable')
        tt = w['det_time_gsj'][self.ps_idx[coord]][order]
        self.gsj_monotone = bool(np.all(np.diff(tt) >= 0))
        self.ps_rec_set = np.unique(self.ps_lastrec)

    def summary(self):
        return dict(nticks=int(self.nticks), t_end=self.t_end, t_inj=self.t_inj, t_cult=self.t_cult,
                    qubit_ticks_full=int(self.qt_total[-1]), qudit_rounds_full=float(self.qt_total[-1] / self.tpr),
                    qubit_ticks_stage_full=[int(self.qt_inj[-1]), int(self.qt_cult[-1]), int(self.qt_esc[-1])],
                    peak_live=int(self.live.max()), tpr=self.tpr, gsj_num_layers=int(self.gsj_num_layers),
                    gsj_full=int(self.gsj_full), gsj_multi_time=int(self.gsj_multi_time), gsj_mixed=self.gsj_mixed_records,
                    gsj_monotone=self.gsj_monotone, n_ps=int(len(self.ps_idx)),
                    n_ps_records=int(len(self.ps_rec_set)), ps_rec_range=[int(self.ps_lastrec.min()),
                                                                           int(self.ps_lastrec.max())],
                    ps_tick_range=[int(self.rec_tick[self.ps_lastrec.min()]), int(self.rec_tick[self.ps_lastrec.max()])])


def stage_record_counts(kind, d1):
    """Records of GSJ's injection chunk and of the remaining injection-and-cultivation chunks (the escape follows)."""
    import cultiv
    from cultiv._construction._cultivation_stage import (make_inject_and_cultivate_chunks_d3,
                                                         make_inject_and_cultivate_chunks_d5)
    assert kind == 'e2e'
    chunks = (make_inject_and_cultivate_chunks_d3 if d1 == 3 else make_inject_and_cultivate_chunks_d5)(style='unitary')

    def nm(ch):
        if hasattr(ch, 'circuit'):
            return ch.circuit.num_measurements
        if hasattr(ch, 'chunks') and hasattr(ch, 'repetitions'):
            return sum(nm(c) for c in ch.chunks) * ch.repetitions
        return 0          # reflow: no measurement
    counts = [nm(c) for c in chunks]
    return counts[0], sum(counts[1:]), counts
