"""GSJ's desaturation decoder split into an Xbar sector and a Zbar sector.

We build GSJ's CompiledDesaturationSampler.from_task on the noisy S-proxy circuit (same detectors, same
order as the T circuit).  Its matchable DEM ("gap_dem") has one extra observable detector attached to every
edge that flips Y_L.  Every edge of that DEM lives on X-basis detectors or on Z-basis detectors (GSJ's
coordinate annotation coords[4]; virtual pair nodes inherit the basis of their pair).  An edge on X-basis
detectors is a Z-type error, so its Y_L flip is an Xbar flip; an edge on Z-basis detectors flips Zbar.  We
replace the single observable detector by two (OX, OZ) and decode three times per shot:
    W10 = weight(OX on, OZ off), W01 = weight(OX off, OZ on), W00 = weight(both off).
The two sectors are disconnected, so W10 - W00 = wX(on) - wX(off) and W01 - W00 = wZ(on) - wZ(off):
    gX = |W10 - W00| * dB_per_w, xhat = W10 < W00,  and likewise gZ, zhat.
GSJ's Y_L gap equals min(gX, gZ) when the sectors decouple (unit test in test_decoder.py).
"""
import math
import sys

import numpy as np
import pymatching
import sinter
import stim

import os as _os
GSJ_SRC = _os.environ.get('GSJ_SRC') or _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'gsj', 'src')
if GSJ_SRC not in sys.path:
    sys.path.insert(0, GSJ_SRC)
from cultiv._decoding._desaturation_sampler import CompiledDesaturationSampler  # noqa: E402


def sinter_dem(circuit):
    """The DEM sinter hands to a custom sampler (sinter/_collection/_collection_worker_state._fill_in_task)."""
    try:
        return circuit.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)
    except ValueError:
        try:
            return circuit.detector_error_model(approximate_disjoint_errors=True)
        except ValueError:
            return circuit.detector_error_model(approximate_disjoint_errors=True, flatten_loops=True)


def detector_bases(circuit):
    coords = circuit.get_detector_coordinates()
    out = []
    for d in range(circuit.num_detectors):
        c = coords[d]
        if len(c) <= 4 or c[4] == -9:
            out.append('!')
        else:
            out.append('XXXZZZXZ'[int(c[4])])
    return out


def gsj_virtual_pairs(dem):
    """Replicates the virtual-pair-node numbering of CompiledDesaturationSampler.from_task.

    Returns {virtual node index: frozenset(pair of detectors)}.
    """
    from cultiv._decoding._desaturation_sampler import _DemError
    dem = dem.flattened()
    num_dets = dem.num_detectors
    det_coords = dem.get_detector_coordinates()
    det_bases, det_colors = [], []
    for d in range(num_dets):
        coords = det_coords[d]
        if len(coords) <= 4 or coords[4] == -9:
            det_bases.append('!')
            det_colors.append('_')
            continue
        a = int(coords[4])
        det_bases.append('XXXZZZXZ'[a])
        det_colors.append('rgbrgb__'[a])
    errors = [_DemError.from_error_instruction(inst) for inst in dem if inst.type == 'error']
    virtual_pair_nodes = set()
    for err in errors:
        colors = {det_colors[d] for d in err.det_set}
        bases = {det_bases[d] for d in err.det_set}
        if len(err.det_set) == 3:
            if len(bases) == 1 and colors == {'r', 'g', 'b'}:
                a, b, c = err.det_set
                virtual_pair_nodes.add(frozenset([a, b]))
                virtual_pair_nodes.add(frozenset([a, c]))
                virtual_pair_nodes.add(frozenset([b, c]))
        elif len(err.det_set) == 2 and len(bases) == 1 and (colors == {'r', 'g'} or colors == {'r', 'b'} or colors == {'b', 'g'}):
            a, b = err.det_set
            virtual_pair_nodes.add(frozenset([a, b]))
    out = {}
    for pair in sorted(virtual_pair_nodes, key=lambda e: tuple(sorted(e))):
        out[len(out) + num_dets] = pair
    return out, det_bases


class SectorDecoder:
    def __init__(self, noisy_gsj_circuit):
        self.circuit = noisy_gsj_circuit
        dem0 = sinter_dem(noisy_gsj_circuit)
        task = sinter.Task(circuit=noisy_gsj_circuit, detector_error_model=dem0)
        self.gsj = CompiledDesaturationSampler.from_task(task)
        self.N = noisy_gsj_circuit.num_detectors
        gap_dem = self.gsj.gap_dem
        self.n_gap = gap_dem.num_detectors          # N + V + 1, last one = GSJ's observable detector
        obs_det = self.n_gap - 1
        self.OX, self.OZ = obs_det, obs_det + 1
        self.n_all = self.n_gap + 1
        base = detector_bases(noisy_gsj_circuit) + ['?'] * (self.n_gap - self.N)
        vpairs, _ = gsj_virtual_pairs(dem0)
        assert len(vpairs) == self.n_gap - 1 - self.N
        for k, pair in vpairs.items():
            bs = {base[d] for d in pair}
            assert len(bs) == 1 and bs <= {'X', 'Z'}, (k, pair, bs)
            base[k], = bs
        # parse components of every error instruction
        comps_all = []
        for inst in gap_dem.flattened():
            if inst.type != 'error':
                continue
            comps = [[]]
            for t in inst.targets_copy():
                if t.is_separator():
                    comps.append([])
                else:
                    comps[-1].append(t)
            comps_all.append((inst.args_copy()[0], comps))
        # infer bases of virtual nodes (indices N .. n_gap-2) from the edges they share with real detectors
        for _ in range(3):
            for p, comps in comps_all:
                for comp in comps:
                    ds = [t.val for t in comp if t.is_relative_detector_id() and t.val != obs_det]
                    known = {base[d] for d in ds if base[d] in 'XZ'}
                    if len(known) == 1:
                        b, = known
                        for d in ds:
                            if base[d] == '?':
                                base[d] = b
        self.base = base
        new = stim.DetectorErrorModel()
        coords = gap_dem.get_detector_coordinates()
        for k in range(self.n_all):
            new.append('detector', coords.get(k, [-10, -10, -10]) if k < self.n_gap else [-11, -11, -11],
                       [stim.target_relative_detector_id(k)])
        self.n_edges = {'X': 0, 'Z': 0}
        for p, comps in comps_all:
            targets = []
            for ci, comp in enumerate(comps):
                if ci:
                    targets.append(stim.target_separator())
                ds = [t.val for t in comp if t.is_relative_detector_id() and t.val != obs_det]
                has_obs = any(t.is_logical_observable_id() for t in comp)
                bs = {base[d] for d in ds}
                if len(bs) != 1 or not bs <= {'X', 'Z'}:
                    raise AssertionError(f'edge with mixed or unknown basis: {comp} {bs}')
                b, = bs
                self.n_edges[b] += 1
                for d in ds:
                    targets.append(stim.target_relative_detector_id(d))
                if has_obs:
                    targets.append(stim.target_relative_detector_id(self.OX if b == 'X' else self.OZ))
                    targets.append(stim.target_logical_observable_id(0 if b == 'X' else 1))
            new.append('error', [p], targets)
        self.dem = new
        self.matching = pymatching.Matching.from_detector_error_model(new)
        self.nbytes = -(-self.n_all // 8)
        self.ps_mask = np.zeros(self.N, dtype=np.bool_)
        self.ps_mask[sorted(d for d in self.gsj.postselected_detectors if d < self.N)] = True
        assert all(d < self.N for d in self.gsj.postselected_detectors)
        self.db_per_w = 10 / math.log(10)
        assert abs(self.db_per_w - self.gsj.decibels_per_w) < 1e-9 * self.db_per_w, (self.db_per_w, self.gsj.decibels_per_w)

    def decode_packed(self, dets_packed_N):
        """dets_packed_N: (shots, ceil(N/8)) uint8 little-endian packed detection events of the N detectors.

        Returns xhat, zhat (bool arrays), gX, gZ (dB).
        """
        s = dets_packed_N.shape[0]
        buf = np.zeros((s, self.nbytes), dtype=np.uint8)
        nb = dets_packed_N.shape[1]
        buf[:, :nb] = dets_packed_N
        if self.N % 8:
            buf[:, nb - 1] &= np.uint8((1 << (self.N % 8)) - 1)
        bx = np.uint8(1 << (self.OX % 8))
        bz = np.uint8(1 << (self.OZ % 8))
        jx, jz = self.OX // 8, self.OZ // 8
        _, w00 = self.matching.decode_batch(buf, return_weights=True, bit_packed_shots=True,
                                            bit_packed_predictions=True)
        buf[:, jx] |= bx
        _, w10 = self.matching.decode_batch(buf, return_weights=True, bit_packed_shots=True,
                                            bit_packed_predictions=True)
        buf[:, jx] ^= bx
        buf[:, jz] |= bz
        _, w01 = self.matching.decode_batch(buf, return_weights=True, bit_packed_shots=True,
                                            bit_packed_predictions=True)
        dx = w10 - w00
        dz = w01 - w00
        return dx < 0, dz < 0, np.abs(dx) * self.db_per_w, np.abs(dz) * self.db_per_w

    def decode_bool(self, dets_bool_N):
        return self.decode_packed(np.packbits(dets_bool_N.astype(np.bool_), axis=1, bitorder='little'))
