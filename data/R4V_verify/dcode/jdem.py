"""Joint X/Z detector error model of the pass mirror (D_outer).  Maps every joint mechanism to its X-sector part
(LiftGap2 key of the production X decoder) and Z-sector part (key of the production Z decoder), so that one sector can
be decoded conditioned on the other sector's solution (correlated reweighting)."""
import sys, os, math
from collections import defaultdict
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
PROTO = os.environ.get('PROTOSIM', '@QCAT_ROOT@/root/home/claude/work/protosim')
if PROTO not in sys.path:
    sys.path.insert(0, PROTO)
from jmirror import build_mirror as build_jmirror  # noqa: E402


def lg_key_maps(lg):
    node = {int(d): i for i, d in enumerate(lg.regs)}
    cons = set(getattr(lg, 'cons', []))
    return node, cons


class JointDEM:
    def __init__(self, pir, mX, mZ, lgX, lgZ, lam_soft, rejw='layers', tref='g1'):
        mJ = build_jmirror(pir, 'J', cat_z=0.0, reject_windows=rejw, lam_det=True, window=False, tref=tref,
                           lam_soft=lam_soft, rej_mode='mark')
        self.mJ = mJ
        # joint det index -> ('X', x index) or ('Z', z index)
        xidx = {}
        for j, s in enumerate(mX.det_src):
            if s[0] == 'pir':
                xidx[('pir', s[1])] = j
            elif s[0] == 'lam':
                xidx[('lam',)] = j
            elif s[0] == 'rej':
                xidx[('rej', s[1], s[2])] = j
        zidx = {}
        for j, s in enumerate(mZ.det_src):
            if s[0] == 'pir':
                zidx[('pir', s[1])] = j
        jmap = []
        for s in mJ.det_src:
            if s[0] == 'pirZ':
                jmap.append(('Z', zidx[('pir', s[1])]))
            elif s[0] == 'pir':
                jmap.append(('X', xidx[('pir', s[1])]))
            elif s[0] == 'lam':
                jmap.append(('X', xidx[('lam',)]))
            elif s[0] == 'rej':
                jmap.append(('X', xidx[('rej', s[1], s[2])]))
            else:
                raise KeyError(s)
        assert len(jmap) == mJ.circuit.num_detectors
        nX = sum(1 for a, _ in jmap if a == 'X'); nZ = len(jmap) - nX
        assert nX == mX.circuit.num_detectors and nZ == mZ.circuit.num_detectors, (nX, nZ)
        self.jmap = jmap
        dem = mJ.circuit.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
        nodeX, consX = lg_key_maps(lgX)
        nodeZ, consZ = lg_key_maps(lgZ)
        dropX = set(int(x) for x in getattr(mX, 'flag_cols', []))
        dropZ = set(int(x) for x in getattr(mZ, 'flag_cols', []))
        lamX = lgX.lam
        mechs = []
        for inst in dem.flattened():
            if inst.type != 'error':
                continue
            p = inst.args_copy()[0]
            xs, zs = set(), set()
            o0 = o1 = 0
            for t in inst.targets_copy():
                if t.is_relative_detector_id():
                    a, i = jmap[t.val]
                    (xs if a == 'X' else zs).symmetric_difference_update({i})
                elif t.is_logical_observable_id():
                    if t.val == 0:
                        o0 ^= 1
                    else:
                        o1 ^= 1
            xs -= dropX
            zs -= dropZ
            l = 0
            if lamX is not None and lamX in xs:
                l = 1
                xs.discard(lamX)
            cx = frozenset(xs & consX)
            kx = None
            if xs or o0 or l:
                kx = (tuple(sorted(nodeX[d] for d in xs - consX)), o0, l, cx)
            kz = None
            if zs or o1:
                kz = (tuple(sorted(nodeZ[d] for d in zs - consZ)), o1, 0, frozenset(zs & consZ))
            if kx is None and kz is None:
                continue
            mechs.append((kx, kz, p))
        self.mechs = mechs
        # conditional tables: given an X key (no constraint part), the Z parts with probabilities, and vice versa
        totX = defaultdict(float); totZ = defaultdict(float)
        jxz = defaultdict(lambda: defaultdict(float))
        jzx = defaultdict(lambda: defaultdict(float))
        pureZ = defaultdict(float); pureX = defaultdict(float)
        for kx, kz, p in mechs:
            if kx is not None:
                totX[kx] += p
            if kz is not None:
                totZ[kz] += p
            if kx is not None and kz is not None:
                jxz[kx][kz] += p
                jzx[kz][kx] += p
            elif kz is not None:
                pureZ[kz] += p
            else:
                pureX[kx] += p
        self.totX, self.totZ, self.jxz, self.jzx, self.pureX, self.pureZ = totX, totZ, jxz, jzx, pureX, pureZ
        nY = sum(1 for kx, kz, p in mechs if kx is not None and kz is not None)
        pY = sum(p for kx, kz, p in mechs if kx is not None and kz is not None)
        self.notes = dict(mechs=len(mechs), correlated=nY, p_correlated=pY,
                          p_pureX=sum(pureX.values()), p_pureZ=sum(pureZ.values()))

    def partners(self, keys, direction='XZ', pmin=0.02):
        """keys: sector-A keys (reg tuple, o, l) of A's solution; returns {B key: conditional probability}."""
        tab = self.jxz if direction == 'XZ' else self.jzx
        tot = self.totX if direction == 'XZ' else self.totZ
        out = {}
        for k in keys:
            kk = (k[0], k[1], k[2], frozenset())
            if kk not in tab:
                continue
            T = tot[kk]
            for kb, p in tab[kk].items():
                q = p / T
                if q < pmin:
                    continue
                out[kb] = 1 - (1 - out.get(kb, 0.0)) * (1 - q)
        return out
