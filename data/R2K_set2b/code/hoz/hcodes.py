"""Source and target codes of the hand-off (agent G12).

Source codes are rebuilt from protosim's gadgets/outer.py and checked against the design's <pir>.outer.json:
  set 1  shor_49  (gadgets.outer.shor_code(7)),          Zbar = Z on qubit 0 of every block, Xbar = X on block 0
  set 2  bb42m0   (gadgets.outer.bb42_code(0, 'mixed')),   Zbar_1 = Z on 9,10,11,33,34,35, Xbar_1 = X on 1,3,8,11,12,16,23
Target: 15 x 15 rotated surface code (gadgets.outer.surface_code(15)), Zbar = Z on column `col`, Xbar = X on row 0.
"""
import json, os, sys
import numpy as np
import stim
PROTOSIM = (os.environ.get('PROTOSIM') or ('@QCAT_ROOT@/root/home/claude/work/protosim' if os.path.isdir('@QCAT_ROOT@/root/home/claude/work/protosim') else os.getcwd()))
if PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)
from gadgets import outer as O  # noqa: E402

BB42_JSON = os.path.join(os.path.dirname(PROTOSIM), 'bb42_data.json')


def source_code(pir_path):
    stem = pir_path[:-4]
    o = json.load(open(stem + '.outer.json'))
    if o['family'] == 'bb':
        c = O.bb42_code(row=0, basis='mixed')
        d = json.load(open(BB42_JSON))
        alt = d['alt_basis_mixed']
        n = c['n']
        Zl = np.zeros((6, n), dtype=np.uint8); Xl = np.zeros((6, n), dtype=np.uint8)
        for j in range(6):
            Zl[j, alt['zbar'][j]['columns']] = 1
            Xl[j, alt['xbar'][j]['columns']] = 1
        c['Zlog'] = Zl; c['Xlog'] = Xl
        c['dpass'] = 6
    elif o['family'] == 'shor':
        c = O.shor_code(7)
        n = c['n']
        c['Zlog'] = np.array([c['zL']], dtype=np.uint8); c['Xlog'] = np.array([c['xL']], dtype=np.uint8)
        c['dpass'] = 7
    else:
        raise ValueError(o['family'])
    for k in ('HX', 'HZ', 'column'):
        assert np.array_equal(np.array(c[k]), np.array(o[k])), k
    # data ids of the pass are 0..n-1 in local order (OUTERDATA)
    assert o['data_ids'] == list(range(c['n'])), 'outer data ids are not 0..n-1'
    zbar = [o['data_ids'].index(q) for q in o['zbar']]
    xbar = [o['data_ids'].index(q) for q in o['xbar']]
    assert sorted(zbar) == sorted(np.flatnonzero(c['Zlog'][0]).tolist())
    assert sorted(xbar) == sorted(np.flatnonzero(c['Xlog'][0]).tolist())
    c['zbar_pos'] = zbar
    c['xbar_pos'] = xbar
    c['outer_json'] = o
    return c


def target_code(D=15):
    return O.surface_code(D)


def source_state_prefix(code, qid, rq):
    """Noiseless stim circuit (from |0...0>) preparing the source code with every check +1, logical qubit 1 in a
    Bell pair with the reference qubit rq (Zbar_1 Z_R = Xbar_1 X_R = +1) and logicals 2..k in |+>_L."""
    n = code['n']
    HX = np.array(code['HX'], dtype=np.uint8); HZ = np.array(code['HZ'], dtype=np.uint8)
    rx = O.gf2_rref(HX)[0]; rz = O.gf2_rref(HZ)[0]
    nq = max(max(qid), rq) + 1
    stabs = []
    def pauli(xs=(), zs=(), xr=False, zr=False):
        s = ['_'] * nq
        for q in xs:
            s[qid[q]] = 'X'
        for q in zs:
            s[qid[q]] = 'Z' if s[qid[q]] == '_' else 'Y'
        if xr:
            s[rq] = 'X'
        if zr:
            s[rq] = 'Z' if s[rq] == '_' else 'Y'
        return stim.PauliString(''.join(s))
    for row in rx:
        stabs.append(pauli(xs=np.flatnonzero(row)))
    for row in rz:
        stabs.append(pauli(zs=np.flatnonzero(row)))
    Zl, Xl = code['Zlog'], code['Xlog']
    stabs.append(pauli(zs=np.flatnonzero(Zl[0]), zr=True))
    stabs.append(pauli(xs=np.flatnonzero(Xl[0]), xr=True))
    for j in range(1, len(Xl)):
        stabs.append(pauli(xs=np.flatnonzero(Xl[j])))
    # pad the unused qubits (other qubits of the hand-off) with Z (they start in |0>)
    used = set(qid[q] for q in range(n)) | {rq}
    for q in range(nq):
        if q not in used:
            s = ['_'] * nq; s[q] = 'Z'
            stabs.append(stim.PauliString(''.join(s)))
    tab = stim.Tableau.from_stabilizers(stabs, allow_redundant=False, allow_underconstrained=False)
    circ = tab.to_circuit('elimination')
    # keep only gates on the source data and rq (the padded qubits are identity in an elimination circuit only
    # if their stabilizer is Z; verify by simulation)
    sim = stim.TableauSimulator()
    sim.do(circ)
    for s in stabs:
        assert sim.peek_observable_expectation(s) == 1
    return circ
