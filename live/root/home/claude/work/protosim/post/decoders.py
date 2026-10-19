"""Decoders for post-processing (spec Sec. 6), agent G1.

* ``catalyst_final(fin, info, correct=True)``: the final catalyst string (TMX records in code order) ->
  (lambda, syndrome_zero).  Correct mode: c = LUT_Z[H_X m], lambda = x_L . (m + c) mod 3 (G2's rule, table from
  gadgets/luts).  Strict: lambda = x_L . m and the syndrome H_X m must be zero.
* ``shor_majority(fx, fz, outer)``: set 1 as the document says, from the exact final syndrome (the ideal final
  round): X errors by a majority vote in each block, Z errors by a majority vote over the block signs.
  Returns the logical exponents (a, b) of the output.
* ``OuterDecoder(pir)``: per protocol, the two sector mirrors of post/mirror.py with pymatching (surface code) or
  BP+OSD (BB code); ``decode(detvals, fx, fz)`` returns (a, b) with a = zbar . x_res xor pred_X and
  b = xbar . z_res xor pred_Z.

Output state: X^a Z^b psi_out in the basis {|+>_L, |->_L} (spec Sec. 6); ``fidelity(psi, a, b)``.
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

W = np.exp(2j * np.pi / 3)
OMEGA2 = np.array([(1 + W ** 2) / 2, (1 - W ** 2) / 2])      # |omega^2> in the basis {|+>_L, |->_L}


def fidelity(psi, a, b):
    """psi: (S, 2) complex (components on |+>_L, |->_L); a, b: (S,) logical X and Z exponents.
    Zbar swaps the two components, Xbar flips the sign of the |-> component."""
    psi = np.array(psi, dtype=complex).reshape(-1, 2)
    a = np.asarray(a, dtype=int).reshape(-1)
    b = np.asarray(b, dtype=int).reshape(-1)
    v = psi.copy()
    sw = b == 1
    v[sw] = v[sw][:, ::-1]
    v[a == 1, 1] *= -1
    nrm = np.sum(np.abs(v) ** 2, axis=1)
    ov = v @ OMEGA2.conj()
    return np.abs(ov) ** 2 / np.where(nrm > 0, nrm, 1)


# ---------------------------------------------------------------------------------------------------------------
class CatalystFinal:
    def __init__(self, info):
        """info: the 'catalyst' entry of <stem>.meta.json['meta'] (G2's final_info)."""
        self.info = info
        self.HX = np.array(info['HX'], dtype=np.int64) % 3
        self.xL = np.array(info['xL'], dtype=np.int64) % 3
        self.n = int(info['n'])
        from gadgets.luts import LUT
        self.lut = LUT(info['lut_Z'])

    def decode(self, fin, correct=True):
        """fin: list of strings of n trits.  Returns (lam_correct_or_raw, syndrome_zero)."""
        M = np.array([[int(ch) for ch in s] for s in fin], dtype=np.int64).reshape(-1, self.n)
        S = (M @ self.HX.T) % 3
        syn0 = ~S.any(axis=1)
        if correct:
            Mc = (M + self.lut.corrections(S)) % 3
        else:
            Mc = M
        lam = (Mc @ self.xL) % 3
        return lam, syn0


# ---------------------------------------------------------------------------------------------------------------
def shor_majority(fx, fz, outer):
    """fx, fz: (S, n) final frame bits on the outer data (exact syndrome of the ideal final round)."""
    m = outer['geometry']['m']
    fx = np.asarray(fx, dtype=np.uint8)
    fz = np.asarray(fz, dtype=np.uint8)
    S = fx.shape[0]
    a = np.zeros(S, dtype=np.uint8)
    for r in range(m):
        blk = fx[:, m * r:m * r + m]
        # pattern relative to qubit 0 of the block; majority correction
        rel = blk ^ blk[:, :1]
        flip_all = rel.sum(axis=1) * 2 > m          # majority disagrees with qubit 0 -> qubit 0 is wrong
        corr0 = flip_all.astype(np.uint8)           # correction on qubit 0 after the majority decision
        a ^= blk[:, 0] ^ corr0                      # residual on qubit 0 = block value after correction
    # Z: block signs s_r = parity of z on block r; X checks compare adjacent signs; majority over blocks
    sgn = np.zeros((S, m), dtype=np.uint8)
    for r in range(m):
        sgn[:, r] = fz[:, m * r:m * r + m].sum(axis=1) % 2
    rel = sgn ^ sgn[:, :1]
    flip_all = rel.sum(axis=1) * 2 > m
    b = (sgn[:, 0] ^ flip_all.astype(np.uint8)).astype(np.uint8)   # residual sign of block 0 = Xbar exponent
    return a, b


# ---------------------------------------------------------------------------------------------------------------
class OuterDecoder:
    def __init__(self, pir_path, bposd_kw=None, shor='majority'):
        """shor='majority' (the document's decoder, default) or 'matching' (pymatching on the mirrors; it sees an
        X-check hook as one fault, which the final-round majority vote turns into Xbar when the hook leaves 3 and 4
        flipped qubits on the two blocks)."""
        from post.mirror import build_mirror
        stem = pir_path[:-4] if pir_path.endswith('.pir') else pir_path
        self.outer = json.load(open(stem + '.outer.json'))
        self.family = self.outer['family']
        self.shor = shor
        self.zbar_pos = [self.outer['data_ids'].index(q) for q in self.outer['zbar']]
        self.xbar_pos = [self.outer['data_ids'].index(q) for q in self.outer['xbar']]
        self.mirrors = {}
        if self.family == 'shor' and shor == 'majority':
            return
        for s in 'XZ':
            m = build_mirror(pir_path, s)
            if self.family == 'bb':
                m.make_bposd(**(bposd_kw or {}))
            else:
                m.make_matching()
            self.mirrors[s] = m

    def decode(self, detvals, fx, fz):
        fx = np.asarray(fx, dtype=np.uint8)
        fz = np.asarray(fz, dtype=np.uint8)
        if self.family == 'shor' and self.shor == 'majority':
            return shor_majority(fx, fz, self.outer)
        a0 = fx[:, self.zbar_pos].sum(axis=1) % 2
        b0 = fz[:, self.xbar_pos].sum(axis=1) % 2
        px = self.mirrors['X'].decode(self.mirrors['X'].syndromes(detvals))
        pz = self.mirrors['Z'].decode(self.mirrors['Z'].syndromes(detvals))
        return (a0 ^ px).astype(np.uint8), (b0 ^ pz).astype(np.uint8)
