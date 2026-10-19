"""Pauli-frame sampler for exact-T cultivation.

The noisy circuit with every T removed (T acts as the identity on Pauli frames) is run in a
stim.FlipSimulator with stabilizer randomization disabled, in segments split at the T layers.  At each
layer we read the X component of the frame on the T qubits: an X or Y there flips T <-> T_DAG (tau).
At the end we read the detector flips and the flips of the observables
    0: Xbar = MPP(Xbar_final) xor records a
    1: Zbar = MPP(Zbar_final) xor records b
    2: GSJ's Y_L = final Y_L record xor records c   (for cross checks only)
    3 + j: parity of the feedback record set of qubit j of the classically controlled d1 = 5 check
"""
import numpy as np
import stim

from circuits import (build_stream, stream_segments, strip_observables, frame_circuit_tail, logical_split,
                      d5_check_feedback)


class FrameSampler:
    def __init__(self, kind, d1, noise, p, cult_mode='t_world'):
        self.kind, self.d1, self.noise, self.p = kind, d1, noise, p
        stream, info = build_stream(kind, d1, noise, p)
        self.stream = stream
        self.info = info
        self.L = logical_split(kind, d1, cult_mode=cult_mode)
        self.fb = d5_check_feedback(kind, d1)
        self.fb_sets = [self.fb['R'][q] for q in self.fb['data']]
        segs = [strip_observables(s) for s in stream_segments(stream)]
        nmeas = sum(s.num_measurements for s in segs)
        assert nmeas == self.L['nmeas']
        segs[-1] = segs[-1] + frame_circuit_tail(self.L, nmeas, self.fb_sets)
        self.segs = segs
        full = stim.Circuit()
        for s in segs:
            full += s
        self.full = full
        self.num_qubits = full.num_qubits
        self.num_dets = full.num_detectors
        self.T = info['T']                      # list of (loc, qubit, sign, layer)
        self.nT = len(self.T)
        self.layers = info['layers']            # list of lists of loc
        self.T_qubit = np.array([q for (_, q, _, _) in self.T], dtype=np.int64)
        self.T_sign = np.array([s for (_, _, s, _) in self.T], dtype=np.int64)
        self.T_layer = np.array([ly for (_, _, _, ly) in self.T], dtype=np.int64)
        assert len(segs) == len(self.layers) + 1
        # classically controlled T locations (d1 = 5 check): the last 2*19 locations in time order;
        # fb_index[loc] = index j of the qubit's feedback record set (observable 3 + j), -1 for plain T
        data = self.fb['data']
        na = 2 * len(data)
        self.adaptive = np.zeros(self.nT, dtype=np.bool_)
        self.fb_index = np.full(self.nT, -1, dtype=np.int64)
        if na:
            self.adaptive[self.nT - na:] = True
            qs = sorted(self.T_qubit[self.nT - na:].tolist())
            assert qs == sorted(data * 2), 'classically controlled locations are not the d5 check'
            for loc in range(self.nT - na, self.nT):
                self.fb_index[loc] = data.index(int(self.T_qubit[loc]))

    def sample(self, batch, seed):
        """Returns tau (batch, nT) bool, dets (batch, ndet) bool, obs (batch, 3) bool."""
        sim = stim.FlipSimulator(batch_size=batch, disable_stabilizer_randomization=True,
                                 num_qubits=self.num_qubits, seed=seed)
        tau = np.zeros((batch, self.nT), dtype=np.bool_)
        for i, seg in enumerate(self.segs):
            sim.do(seg)
            if i < len(self.layers):
                xs = sim.to_numpy(output_xs=True)[0]          # (num_qubits, batch)
                locs = self.layers[i]
                tau[:, locs] = xs[self.T_qubit[locs], :].T
        _, _, _, dets, obs = sim.to_numpy(transpose=True, output_detector_flips=True, output_observable_flips=True)
        return tau, dets, obs

    def sample_packed(self, batch, seed):
        """Same as sample but detectors bit-packed per shot (batch, ceil(ndet/8)) uint8 little endian."""
        sim = stim.FlipSimulator(batch_size=batch, disable_stabilizer_randomization=True,
                                 num_qubits=self.num_qubits, seed=seed)
        tau = np.zeros((batch, self.nT), dtype=np.bool_)
        for i, seg in enumerate(self.segs):
            sim.do(seg)
            if i < len(self.layers):
                xs = sim.to_numpy(output_xs=True)[0]
                locs = self.layers[i]
                tau[:, locs] = xs[self.T_qubit[locs], :].T
        _, _, _, dets, _ = sim.to_numpy(transpose=True, bit_packed=True, output_detector_flips=True)
        _, _, _, _, obs = sim.to_numpy(transpose=True, output_observable_flips=True)
        return tau, dets, obs
