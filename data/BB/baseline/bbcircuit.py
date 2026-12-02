"""Depth-7 CNOT syndrome-extraction memory circuits for BB codes (Bravyi et al. 2308.07915, Table 5), built
with protosim's own IR (core/ir.py Circuit) so that noise.py can compile them with protosim's SD6/SI1000 passes.

One syndrome cycle = 8 ticks (paper rounds 1..8):
  1: RX(X anc)              CX(R[A1^T] -> Z anc)                 (L data idle)
  2: CX(X anc -> L[A2])     CX(R[A3^T] -> Z anc)
  3: CX(X anc -> R[B2])     CX(L[B1^T] -> Z anc)
  4: CX(X anc -> R[B1])     CX(L[B2^T] -> Z anc)
  5: CX(X anc -> R[B3])     CX(L[B3^T] -> Z anc)
  6: CX(X anc -> L[A1])     CX(R[A2^T] -> Z anc)
  7: CX(X anc -> L[A3])     M(Z anc)                             (R data idle)
  8: MX(X anc)              R(Z anc) for the next cycle          (all data idle)
In the paper's decoder_setup notation: sX = [idle,1,4,3,5,0,2], sZ = [3,5,0,1,2,4,idle] with neighbour index
0,1,2 = A1,A2,A3 (X check on L) / B1,B2,B3 columns (Z check on L) and 3,4,5 = B1,B2,B3 (X on R) /
A1,A2,A3 columns (Z on R).

Z-basis memory (X basis: RX/MX on data, xbar observables, detector roles swapped):
tick 0 resets data and Z ancillas.  Cycles r = 0..rounds-1 start at tick 1 + 8r.  In the last
cycle tick 8 measures the data (M) in place of the Z-ancilla reset.  Detectors (tags give type, round, check):
  Z r=0: Z-ancilla record alone; Z r>0: record xor previous; final 'F': data parity on H_Z row xor last record.
  X r>0 (only if x_dets): X-ancilla record xor previous (not used by the decoder, only for detection statistics).
Observables j = 0..k-1: parity of the data M records on zbar[j] (logicals_<n>.json).
"""
import sys
sys.dont_write_bytecode = True
import json
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
PROTOSIM = '@QCAT_ROOT@/root/home/claude/work/protosim'
if PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)
from core.ir import Circuit  # noqa: E402
sys.path.insert(0, HERE)
from bbcodes import BBCode  # noqa: E402

SX = [None, 1, 4, 3, 5, 0, 2]
SZ = [3, 5, 0, 1, 2, 4, None]


def load_logicals(n):
    with open(os.path.join(HERE, 'logicals_%d.json' % n)) as f:
        return json.load(f)


def check_schedule(code):
    """Every CX layer acts on disjoint qubits; every check meets each of its 6 data qubits exactly once."""
    h = code.h
    for t in range(7):
        used = []
        if SX[t] is not None:
            used += [code.x_nbr(i, SX[t]) for i in range(h)]
        if SZ[t] is not None:
            used += [code.z_nbr(i, SZ[t]) for i in range(h)]
        assert len(used) == len(set(used)), 'layer %d not disjoint' % t
    for i in range(h):
        xs = sorted(code.x_nbr(i, SX[t]) for t in range(7) if SX[t] is not None)
        zs = sorted(code.z_nbr(i, SZ[t]) for t in range(7) if SZ[t] is not None)
        assert xs == sorted(np.flatnonzero(code.HX[i]).tolist()), i
        assert zs == sorted(np.flatnonzero(code.HZ[i]).tolist()), i
    return True


def build_ir(n, rounds, basis='Z', other_dets=True, observables='all', x_dets=None):
    """Ideal circuit in protosim IR.  basis 'Z' (data R, final M, observables zbar) or 'X' (data RX, final MX,
    observables xbar).  Detectors of the memory basis: abs in cycle 0, differences after, final data-derived.
    Detectors of the other type (differences, cycles r > 0) only if other_dets (statistics only).
    Returns (Circuit, info)."""
    if x_dets is not None:
        other_dets = x_dets
    code = BBCode(n)
    check_schedule(code)
    lg = load_logicals(n)
    logs = lg['zbar'] if basis == 'Z' else lg['xbar']
    logs = logs if observables == 'all' else [logs[j] for j in observables]
    c = Circuit()
    h = code.h
    xa = [c.qubit('X%d' % i) for i in range(h)]
    data = [c.qubit('D%d' % q) for q in range(n)]
    za = [c.qubit('Z%d' % i) for i in range(h)]
    c.op(0, 'R' if basis == 'Z' else 'RX', data)
    c.op(0, 'R', za)
    zrec, xrec = [], []
    drec = None
    for r in range(rounds):
        t0 = 1 + 8 * r
        c.op(t0, 'RX', xa)
        for t in range(7):
            pairs = []
            if SX[t] is not None:
                for i in range(h):
                    pairs += [xa[i], data[code.x_nbr(i, SX[t])]]
            if SZ[t] is not None:
                for i in range(h):
                    pairs += [data[code.z_nbr(i, SZ[t])], za[i]]
            c.op(t0 + t, 'CX', pairs)
        zr = c.op(t0 + 6, 'M', za)
        xr = c.op(t0 + 7, 'MX', xa)
        if r < rounds - 1:
            c.op(t0 + 7, 'R', za)
        else:
            drec = c.op(t0 + 7, 'M' if basis == 'Z' else 'MX', data)
        for typ, cur, hist in (('Z', zr, zrec), ('X', xr, xrec)):
            main = typ == basis
            if r == 0 and not main:
                continue
            if not main and not other_dets:
                continue
            for i in range(h):
                terms = [(1, cur[i])] + ([(1, hist[-1][i])] if r > 0 else [])
                c.detector(terms, kind='Q', tags=(typ, 'r%d' % r, 'c%d' % i))
        zrec.append(zr)
        xrec.append(xr)
    Hm, last = (code.HZ, zrec[-1]) if basis == 'Z' else (code.HX, xrec[-1])
    for i in range(h):
        terms = [(1, drec[q]) for q in np.flatnonzero(Hm[i])] + [(1, last[i])]
        c.detector(terms, kind='Q', tags=(basis, 'r%d' % rounds, 'c%d' % i, 'F'))
    for j, sup in enumerate(logs):
        c.detector([(1, drec[q]) for q in sup], kind='Q', tags=('OBS%d' % j,))
    info = dict(n=n, k=len(logs), rounds=rounds, h=h, ticks=1 + 8 * rounds, basis=basis, other_dets=other_dets)
    return c, info


def parse_tags(det_tags):
    """det_tags from pir2stim -> arrays (type 0=Z 1=X, round, check)."""
    typ, rnd, chk = [], [], []
    for tg in det_tags:
        typ.append(0 if tg[0] == 'Z' else 1)
        rnd.append(int(tg[1][1:]))
        chk.append(int(tg[2][1:]))
    return np.array(typ), np.array(rnd), np.array(chk)
