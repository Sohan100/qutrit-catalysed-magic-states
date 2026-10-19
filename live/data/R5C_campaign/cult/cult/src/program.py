"""Compile a noiseless annotated stream (or a plain stim circuit with T/T_DAG markers) into the flat program
run by exactsim.run_program, plus detector bookkeeping."""
import functools

import numpy as np
import stim

from exactsim import OP_1Q, OP_CX, OP_CZ, OP_T, OP_MEAS, OP_RZ, OP_RX, OP_SKIPREC, OP_PAULI

PCODE = {'X': 1, 'Y': 2, 'Z': 3}


@functools.lru_cache(maxsize=None)
def gate_code(name):
    """(xp, xsign, zp, zsign) with G^dag X G = (-1)^xsign P[xp] and G^dag Z G = (-1)^zsign P[zp]."""
    inv = stim.Tableau.from_named_gate(name).inverse()
    out = []
    for ps in (inv.x_output(0), inv.z_output(0)):
        p = ps[0]  # 1=X 2=Y 3=Z
        out += [int(p), 0 if ps.sign == 1 else 1]
    return tuple(out)


class Program:
    """Flat op list.  Build with the add_* methods, then call finish()."""

    def __init__(self, n):
        self.n = n
        self.ops = []
        self.codes = []
        self.code_index = {}
        self.pp = []
        self.pq = []
        self.nrec = 0
        self.nT = 0
        self.T_info = []      # (loc, qubit, base sign)

    def _code(self, name):
        if name not in self.code_index:
            self.code_index[name] = len(self.codes)
            self.codes.append(gate_code(name))
        return self.code_index[name]

    def add_1q(self, name, q):
        if name == 'I':
            return
        self.ops.append((OP_1Q, q, self._code(name), 0, 0))

    def add_cx(self, a, b):
        self.ops.append((OP_CX, a, b, 0, 0))

    def add_cz(self, a, b):
        self.ops.append((OP_CZ, a, b, 0, 0))

    def add_t(self, q, loc, sign, fb_index=-1):
        """T (sign +1) or T_DAG (sign -1); fb_index >= 0 makes the orientation classically controlled."""
        self.ops.append((OP_T, q, loc, sign, fb_index))
        self.nT = max(self.nT, loc + 1)
        self.T_info.append((loc, q, sign))

    def add_pauli(self, q, p):
        self.ops.append((OP_PAULI, q, PCODE[p], 0, 0))

    def _plist(self, terms):
        start = len(self.pp)
        for (p, q) in terms:
            self.pp.append(PCODE[p])
            self.pq.append(q)
        return start, len(terms)

    def add_measure(self, terms, record=True):
        start, ln = self._plist(terms)
        r = -1
        if record:
            r = self.nrec
            self.nrec += 1
        self.ops.append((OP_MEAS, start, ln, r, 0))
        return r

    def add_reset(self, basis, q, record=False):
        """Reset.  record=True gives the internal measurement a record slot (used by tests to force it)."""
        start, _ = self._plist([(basis, q)])
        r = -1
        if record:
            r = self.nrec
            self.nrec += 1
        self.ops.append((OP_RZ if basis == 'Z' else OP_RX, q, start, r, 0))

    def add_skip_record(self):
        r = self.nrec
        self.nrec += 1
        self.ops.append((OP_SKIPREC, 0, 0, r, 0))
        return r

    def add_instruction(self, inst, skip_first_group_of_this_mpp=False):
        n = inst.name
        ts = inst.targets_copy()
        if n in ('DETECTOR', 'OBSERVABLE_INCLUDE', 'QUBIT_COORDS', 'SHIFT_COORDS', 'TICK'):
            return
        if n == 'CX':
            for j in range(0, len(ts), 2):
                self.add_cx(ts[j].value, ts[j + 1].value)
        elif n == 'CZ':
            for j in range(0, len(ts), 2):
                self.add_cz(ts[j].value, ts[j + 1].value)
        elif n in ('M', 'MZ'):
            for t in ts:
                assert not t.is_inverted_result_target
                self.add_measure([('Z', t.value)])
        elif n == 'MX':
            for t in ts:
                assert not t.is_inverted_result_target
                self.add_measure([('X', t.value)])
        elif n in ('R', 'RZ'):
            for t in ts:
                self.add_reset('Z', t.value)
        elif n == 'RX':
            for t in ts:
                self.add_reset('X', t.value)
        elif n == 'MPP':
            for gi, g in enumerate(inst.target_groups()):
                assert not any(t.is_inverted_result_target for t in g)
                if gi == 0 and skip_first_group_of_this_mpp:
                    self.add_skip_record()
                else:
                    self.add_measure([(t.pauli_type, t.value) for t in g])
        elif n in ('X', 'Y', 'Z'):
            for t in ts:
                self.add_pauli(t.value, n)
        else:
            g = stim.gate_data(n)
            if g.is_single_qubit_gate and g.is_unitary:
                for t in ts:
                    self.add_1q(n, t.value)
            else:
                raise NotImplementedError(str(inst))

    def finish(self):
        self.ops_arr = np.array(self.ops, dtype=np.int64).reshape(-1, 5)
        self.codes_arr = np.array(self.codes if self.codes else [(1, 0, 3, 0)], dtype=np.int64).reshape(-1, 4)
        self.pp_arr = np.array(self.pp if self.pp else [0], dtype=np.int64)
        self.pq_arr = np.array(self.pq if self.pq else [0], dtype=np.int64)
        return self


def program_from_stream(stream, n, skip_final_first_group=True, fb_index_of_loc=None):
    """Noiseless stream (build_stream(..., p=0)) -> Program.  The first product group of the last MPP
    (GSJ's Y_L) is not measured (record kept as 0); we read the logical Bloch vector instead.
    fb_index_of_loc: optional dict T location -> feedback index (classically controlled orientation)."""
    fb_index_of_loc = fb_index_of_loc or {}
    prog = Program(n)
    last_mpp = max(i for i, it in enumerate(stream) if it[0] == 'op' and it[1].name == 'MPP')
    for i, it in enumerate(stream):
        if it[0] == 'op':
            prog.add_instruction(it[1], skip_first_group_of_this_mpp=(skip_final_first_group and i == last_mpp))
        elif it[0] == 'T':
            _, loc, q, s, layer = it
            prog.add_t(q, loc, s, fb_index=fb_index_of_loc.get(loc, -1))
    return prog.finish()


def detector_csr(dets, nrec):
    ptr = [0]
    rec = []
    for d in dets:
        s = set()
        for r in d:
            s ^= {r}
        rec += sorted(s)
        ptr.append(len(rec))
    return np.array(ptr, dtype=np.int64), np.array(rec if rec else [0], dtype=np.int64)


def check_csr(dets, ps_mask, nrec):
    """For each record index, the postselected detectors whose last record it is."""
    lists = [[] for _ in range(nrec)]
    for d, recs in enumerate(dets):
        if ps_mask[d] and recs:
            lists[max(recs)].append(d)
    ptr = [0]
    out = []
    for r in range(nrec):
        out += lists[r]
        ptr.append(len(out))
    return np.array(ptr, dtype=np.int64), np.array(out if out else [0], dtype=np.int64)
