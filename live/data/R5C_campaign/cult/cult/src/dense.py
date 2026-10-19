"""Dense complex128 state-vector reference simulator that runs the same compiled programs as exactsim."""
import functools
import math

import numpy as np
import stim

from exactsim import OP_1Q, OP_CX, OP_CZ, OP_T, OP_MEAS, OP_RZ, OP_RX, OP_SKIPREC, OP_PAULI

PX = np.array([[0, 1], [1, 0]], dtype=np.complex128)
PY = np.array([[0, -1j], [1j, 0]], dtype=np.complex128)
PZ = np.array([[1, 0], [0, -1]], dtype=np.complex128)
PMAT = {1: PX, 2: PY, 3: PZ}


@functools.lru_cache(maxsize=None)
def gate_matrix_from_code(code):
    """Recover a 2x2 unitary from (xp, xs, zp, zs) = G^dag X G, G^dag Z G by searching stim's named gates."""
    from program import gate_code
    for g in stim.gate_data().values():
        if g.is_single_qubit_gate and g.is_unitary and gate_code(g.name) == tuple(code):
            u = np.array(stim.Tableau.from_named_gate(g.name).to_unitary_matrix(endian='little'),
                         dtype=np.complex128)
            # stim returns complex64; snap every entry to the exact value a + ib, a, b in {0, +-1/2, +-1/sqrt2, +-1}
            vals = np.array([0, 0.5, -0.5, 1 / math.sqrt(2), -1 / math.sqrt(2), 1, -1])
            re = vals[np.argmin(np.abs(u.real[..., None] - vals), axis=-1)]
            im = vals[np.argmin(np.abs(u.imag[..., None] - vals), axis=-1)]
            u = re + 1j * im
            assert np.allclose(u @ u.conj().T, np.eye(2), atol=1e-14)
            return u
    raise KeyError(code)


class Dense:
    def __init__(self, n):
        self.n = n
        self.psi = np.zeros(1 << n, dtype=np.complex128)
        self.psi[0] = 1

    def _view(self, q):
        return self.psi.reshape(1 << (self.n - q - 1), 2, 1 << q)

    def apply_1q(self, U, q):
        v = self._view(q)
        a = v[:, 0, :].copy()
        b = v[:, 1, :].copy()
        v[:, 0, :] = U[0, 0] * a + U[0, 1] * b
        v[:, 1, :] = U[1, 0] * a + U[1, 1] * b

    def apply_cx(self, c, t):
        idx = np.arange(1 << self.n)
        sel = ((idx >> c) & 1) == 1
        src = idx.copy()
        src[sel] = idx[sel] ^ (1 << t)
        self.psi = self.psi[src]

    def apply_cz(self, a, b):
        idx = np.arange(1 << self.n)
        sel = (((idx >> a) & 1) & ((idx >> b) & 1)) == 1
        self.psi[sel] *= -1

    def apply_phase(self, q, ph):
        idx = np.arange(1 << self.n)
        self.psi[((idx >> q) & 1) == 1] *= ph

    def pauli_apply(self, terms, vec):
        """Returns (P_1 P_2 ... P_k) vec for terms = [P_1, ..., P_k] (operator product in list order)."""
        out = vec.copy()
        save = self.psi
        self.psi = out
        for (p, q) in reversed(terms):
            self.apply_1q(PMAT[p], q)
        out = self.psi
        self.psi = save
        return out

    def measure(self, terms, forced=-1, rng=None):
        Mpsi = self.pauli_apply(terms, self.psi)
        ev = float(np.vdot(self.psi, Mpsi).real)
        p0 = min(1.0, max(0.0, 0.5 * (1 + ev)))
        if forced >= 0:
            m = forced
        else:
            m = 0 if rng.random() < p0 else 1
        pm = p0 if m == 0 else 1 - p0
        if pm < 1e-14:
            return m, -1.0
        sg = 1 if m == 0 else -1
        self.psi = 0.5 * (self.psi + sg * Mpsi)
        self.psi /= np.linalg.norm(self.psi)
        return m, pm

    def expectation(self, terms, extra_ph=0):
        Mpsi = self.pauli_apply(terms, self.psi)
        v = np.vdot(self.psi, Mpsi) * (1j ** extra_ph)
        return v.real, v.imag


def run_dense(prog, tflip, forced, seed=0, final_terms=()):
    """Run a Program on the dense simulator.  Returns (records, probs, final expectations)."""
    rng = np.random.default_rng(seed)
    d = Dense(prog.n)
    rec = np.zeros(max(1, prog.nrec), dtype=np.int64)
    prob = np.zeros(max(1, prog.nrec))
    for row in prog.ops_arr:
        op, a, b, c, _ = (int(v) for v in row)
        if op == OP_1Q:
            d.apply_1q(gate_matrix_from_code(tuple(int(v) for v in prog.codes_arr[b])), a)
        elif op == OP_CX:
            d.apply_cx(a, b)
        elif op == OP_CZ:
            d.apply_cz(a, b)
        elif op == OP_PAULI:
            d.apply_1q(PMAT[b], a)
        elif op == OP_T:
            sgn = c * (-1 if tflip[b] else 1)
            d.apply_phase(a, np.exp(1j * math.pi / 4 * sgn))
        elif op in (OP_MEAS, OP_RZ, OP_RX):
            if op == OP_MEAS:
                start, ln, ri = a, b, c
            else:
                start, ln, ri = b, 1, c
            terms = [(int(prog.pp_arr[t]), int(prog.pq_arr[t])) for t in range(start, start + ln)]
            f = int(forced[ri]) if ri >= 0 else -1
            m, pm = d.measure(terms, f, rng)
            if pm < 0:
                return None
            if op == OP_RZ and m == 1:
                d.apply_1q(PX, a)
            if op == OP_RX and m == 1:
                d.apply_1q(PZ, a)
            if ri >= 0:
                rec[ri] = m
                prob[ri] = pm
        elif op == OP_SKIPREC:
            rec[c] = 0
            prob[c] = 1
    fin = [d.expectation(t, ph) for (t, ph) in final_terms]
    return rec, prob, fin, d
