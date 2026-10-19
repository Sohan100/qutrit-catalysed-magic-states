"""Growth sampling with per-shot frame injection (agent G3).

    det, obs = sample_growth(G, fx_S, fz_S, seed)
      fx_S, fz_S: (S, R0*C0) uint8, the pass's final frame on the outer data (data order = pass data index r*C0+c)
      det: (S, len(G.dets)) uint8 detector flips of the growth (first-round references not applied: absolute)
      obs: (S, 2) uint8, obs 0 = Zbar of the D x D code (X part of the final frame), obs 1 = Xbar (Z part)

stim.FlipSimulator with stabilizer randomization off: a pure Pauli-propagation of (injected frame + the growth's
own noise) through the growth circuit.  Detector and observable flips are exact for every detector and observable
that is deterministic in the noiseless growth of a code state (all of G.dets and both logicals are).
"""
import numpy as np
import stim

_CACHE = {}


def _circ(G):
    key = id(G)
    if key not in _CACHE:
        _CACHE[key] = G.sampling_circuit()
    return _CACHE[key]


def sample_growth(G, fx_S, fz_S, seed, batch=4096):
    sc = _circ(G)
    S = fx_S.shape[0]
    nS = G.R0 * G.C0
    assert fx_S.shape == (S, nS) and fz_S.shape == (S, nS)
    nd = sc.num_detectors
    det = np.zeros((S, nd), dtype=np.uint8)
    obs = np.zeros((S, 2), dtype=np.uint8)
    for k, s0 in enumerate(range(0, S, batch)):
        n = min(batch, S - s0)
        B = batch
        sim = stim.FlipSimulator(batch_size=B, disable_stabilizer_randomization=True, num_qubits=G.nq_local,
                                 seed=int(seed) * 1000003 + k)
        sim.do(G.prep)
        mx = np.zeros((nS, B), dtype=np.bool_)
        mz = np.zeros((nS, B), dtype=np.bool_)
        mx[:, :n] = fx_S[s0:s0 + n].T.astype(bool)
        mz[:, :n] = fz_S[s0:s0 + n].T.astype(bool)
        if mx.any():
            sim.broadcast_pauli_errors(pauli='X', mask=mx)
        if mz.any():
            sim.broadcast_pauli_errors(pauli='Z', mask=mz)
        sim.do(sc)
        d = sim.get_detector_flips()
        o = sim.get_observable_flips()
        det[s0:s0 + n] = d[:, :n].T
        obs[s0:s0 + n] = o[:, :n].T
    return det, obs


def apply_refs(G, det, mZ, mX):
    """Joint detector values: first-round detectors with a reference get xor m_last of their S check.
    mZ, mX: (S, nZ_S), (S, nX_S) last noisy records of the pass's Z and X checks (common.OuterInfo.m_last)."""
    out = det.copy()
    for j, d in enumerate(G.dets):
        if d['ref'] is None:
            continue
        typ, a = d['ref']
        out[:, j] ^= (mZ[:, a] if typ == 'Z' else mX[:, a])
    return out
