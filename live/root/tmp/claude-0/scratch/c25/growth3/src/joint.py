"""Joint decoding circuits (agent G3): the pass's stim mirror without its ideal final round, followed by the growth.

    J = JointModel(pir, G, q)           # G = growth.Growth(...); q = the production lam_soft of this point
    J.m['X'], J.m['Z']                  # SectorMirror objects over the joint circuits (det_src extended by
                                        # ('growth', j) entries, j = index into G.dets)
    synd = J.syndromes(sector, D, gdet) # D: (S, ndet_pir) pass detector values, gdet: (S, len(G.dets)) growth
                                        # detector values (first-round ones already xor-ed with m_last)

The mirrors are built with the production options of SoftAnalyzer(policy='tl2s', rejw='layers', xdec='lift2',
tref='g1', rej_mode='mark') (post/soft.py): cat_z = 0, X sector with the layer rejection windows, the lambda detector
and the gate-1 observable reference.  The growth qubits are mapped onto the pass's outer data (S data, local id
r*C0+c -> outer data_ids[r*C0+c]) and onto fresh ids above every mirror qubit.  The ideal final round's ops stay in
the mirror (noiseless; they return SI1000-compiled data to the standard basis, as the engine's final frame is), only
its FINAL detectors and the end observable go.  A first-round growth detector with a reference compares with the
mirror record of the last noisy pass record of that S check (the FINAL detector's older record).  The end observable
is Zbar (sector X) or Xbar (sector Z) of the D x D code.
"""
import os
import sys

import numpy as np
import stim

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import jmirror  # noqa: E402
from post.mirror import SectorMirror  # noqa: E402
from post.soft import pir_det_tags  # noqa: E402


def mirror_kwargs(sector, q):
    if sector == 'X':
        return dict(cat_z=0.0, reject_windows='layers', lam_det=True, window=False, tref='g1', lam_soft=q,
                    rej_mode='mark')
    return dict(cat_z=0.0, reject_windows=None, lam_det=True, window=False, tref='g1', lam_soft=q, rej_mode='drop')


def remap(circ, qmap):
    out = stim.Circuit()
    for inst in circ:
        if inst.name == 'TICK':
            out.append('TICK')
            continue
        tg = []
        for t in inst.targets_copy():
            assert t.is_qubit_target and not t.is_inverted_result_target, (inst, t)
            tg.append(qmap[t.value])
        out.append(inst.name, tg, inst.gate_args_copy())
    return out


class JointModel:
    def __init__(self, pir, G, q, oi=None, growth=True, sectors='XZ'):
        self.pir = pir
        self.G = G
        self.oi = oi or C.OuterInfo(pir)
        assert (self.oi.R, self.oi.C, self.oi.col, self.oi.xrow) == (G.R0, G.C0, G.c0, 0), \
            ((self.oi.R, self.oi.C, self.oi.col, self.oi.xrow), (G.R0, G.C0, G.c0))
        self.tags = pir_det_tags(pir)
        self.m = {}
        self.sel = {}
        for s in sectors:
            m = jmirror.build_mirror(pir, s, final=not growth, **mirror_kwargs(s, q))
            if growth:
                self._append_growth(m, s)
            self.m[s] = m
            # non post-selected flags are not part of the decoding problem (as post/soft.py)
            m.flag_cols = [j for j, src in enumerate(m.det_src) if src[0] == 'pir' and 'FLAG' in self.tags[src[1]]
                           and 'PS' not in self.tags[src[1]]]

    def qmap(self, m):
        G = self.G
        nq_mirror = max(m.circuit.num_qubits, int(self.oi.meta['nqubits']) + 64)
        off = nq_mirror + 16
        data = self.oi.data_ids
        qm = {}
        for k in range(G.nq_local):
            qm[k] = data[k] if k < G.R0 * G.C0 else off + k
        return qm

    def _append_growth(self, m, sector):
        G, oi = self.G, self.oi
        qm = self.qmap(m)
        c = m.circuit
        n0 = m.nrec_m
        assert n0 == c.num_measurements
        c += remap(G.body0, qm)
        typ = 'Z' if sector == 'X' else 'X'
        mpp, idx = G.mpp_block(qmap=qm, types=(typ,))
        c += mpp
        ntot = n0 + G.nrec_body + len(idx)
        assert ntot == c.num_measurements
        sel = [j for j, d in enumerate(G.dets) if d['sector'] == sector]
        for j in sel:
            d = G.dets[j]
            tg = []
            for r in d['recs']:
                k = (n0 + G.nrec_body + idx[(r[1], r[2])]) if isinstance(r, tuple) else (n0 + r)
                tg.append(stim.target_rec(k - ntot))
            if d['ref'] is not None:
                typ_, a = d['ref']
                assert typ_ == typ
                last = oi.final[(typ_, a)][2]
                assert last is not None
                tg.append(stim.target_rec(m.pir2m[last] - ntot))
            c.append('DETECTOR', tg)
            m.det_src.append(('growth', j))
            m.det_class.append('outer')
        if sector == 'X':
            c.append('OBSERVABLE_INCLUDE', [stim.target_z(qm[x]) for x in G.zbar_big], 0)
        else:
            c.append('OBSERVABLE_INCLUDE', [stim.target_x(qm[x]) for x in G.xbar_big], 0)
        m._dem = None
        self.sel[sector] = np.array(sel, dtype=np.int64)

    def syndromes(self, sector, D, gdet=None):
        """Joint syndrome rows: the mirror's PIR / virtual / rej / lam columns from the pass detectors D, then the
        growth columns from gdet (columns of G.dets)."""
        m = self.m[sector]
        npass = sum(1 for s in m.det_src if s[0] != 'growth')
        sub = SectorMirror(m.sector, None, m.det_src[:npass], m.ndet_pir, m.chains_info, m.notes)
        out = np.zeros((D.shape[0], len(m.det_src)), dtype=np.uint8)
        out[:, :npass] = sub.syndromes(D)
        if npass < len(m.det_src):
            out[:, npass:] = gdet[:, self.sel[sector]]
        if m.flag_cols:
            out[:, m.flag_cols] = 0
        return out
