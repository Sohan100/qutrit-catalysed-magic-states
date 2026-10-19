"""Soft policy for hypergraph outer codes (set 2, BB [[42,6,6]]): the tl2s rule of post/soft.py for the catalyst and the
flags, exact complementary gaps (post/hypergap.py) in both outer sectors, and the loop-sum posterior
(post/loopsum.py) for the error estimate.

    A = SoftBB(pir_path, lam_soft=q)
    sh = A.load(shots_jsonl)                   # D, fx, fz, psi, ok (tl2s rule)
    dec = A.decode(sh, only=sh['ok'])          # a, b, F, gX, gZ, solutions
"""
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from post.decoders import fidelity, CatalystFinal  # noqa: E402
from post.mirror import build_mirror  # noqa: E402
from post.softcat import CatalystSeries  # noqa: E402
from post.hypergap import HyperGap  # noqa: E402
from post.soft import pir_det_tags  # noqa: E402


class SoftBB:
    def __init__(self, pir_path, lam_soft=0.0, rejw='layers', tref='g1'):
        self.pir = pir_path
        stem = pir_path[:-4]
        self.outer = json.load(open(stem + '.outer.json'))
        self.tags = pir_det_tags(pir_path)
        self.ndet = max(self.tags) + 1 if self.tags else 0
        self.zbar_pos = [self.outer['data_ids'].index(q) for q in self.outer['zbar']]
        self.xbar_pos = [self.outer['data_ids'].index(q) for q in self.outer['xbar']]
        self.cser = CatalystSeries(pir_path)
        # Steane-measured catalysts (QLINK_CATBLOCK) use the qudit-level rule of post/softcat_q.py (main session
        # 2026-10-06); BB_CATRULE=tl2 forces the per-check TL2 rule with a zero final syndrome
        self.qrule = None
        if os.environ.get('BB_CATRULE', 'auto') != 'tl2':
            with open(pir_path) as fh:
                steane = any(l.startswith('QLINK_CATBLOCK') for l in fh)
            if steane:
                from post.softcat_q import QuditRule
                self.qrule = QuditRule(pir_path)
        wmeta = json.load(open(stem + '.meta.json'))
        self.catfinal = CatalystFinal(wmeta['meta']['catalyst'])
        self.m = {}
        self.dec = {}
        for s in 'XZ':
            m = build_mirror(pir_path, s, cat_z=0.0, reject_windows=(rejw if s == 'X' else None), lam_det=True,
                             window=False, tref=tref, lam_soft=lam_soft, rej_mode=('mark' if s == 'X' else 'drop'))
            drop = [j for j, src in enumerate(m.det_src) if src[0] == 'pir' and 'FLAG' in self.tags[src[1]]
                    and 'PS' not in self.tags[src[1]]]
            m.flag_cols = drop
            self.m[s] = m
            self.dec[s] = HyperGap(m, drop_dets=drop)

    def load(self, path):
        rows = [json.loads(l) for l in open(path)]
        keep = [d for d in rows if d.get('st') in ('accepted', 'completed') and 'fin' in d]
        S = len(keep)
        D = np.zeros((S, self.ndet), dtype=np.uint8)
        fx = np.zeros((S, len(self.outer['data_ids'])), dtype=np.uint8)
        fz = np.zeros_like(fx)
        psi = np.zeros((S, 2), dtype=complex)
        nf = np.zeros(S, dtype=int)
        for i, d in enumerate(keep):
            for j in d.get('det', []):
                D[i, j] = 1
            fx[i] = [int(ch) for ch in d['fx']] if isinstance(d['fx'], str) else d['fx']
            fz[i] = [int(ch) for ch in d['fz']] if isinstance(d['fz'], str) else d['fz']
            p = d['psi']
            psi[i] = [p[0] + 1j * p[1], p[2] + 1j * p[3]]
            nf[i] = d.get('nf', -1)
        ps = np.array([('PS' in self.tags[j]) for j in range(self.ndet)], dtype=bool)
        fin = [d['fin'] for d in keep]
        if S and self.qrule is not None:
            catok, M = self.qrule.accept(D, fin)
            lam = self.qrule.lam(M)
            syn0 = ~((M @ self.qrule.HX.T) % 3).any(axis=1)
            ok = (lam == 1) & catok & ~(D[:, ps].any(axis=1))
        elif S:
            lam, syn0 = self.catfinal.decode(fin, correct=False)
            lam = np.asarray(lam)
            syn0 = np.asarray(syn0)
            catok = syn0 & self.cser.accept_matrix2(D)
            ok = (lam == 1) & catok & ~(D[:, ps].any(axis=1))
        else:
            ok = np.zeros(0, dtype=bool)
            lam = np.zeros(0, dtype=int)
            syn0 = np.zeros(0, dtype=bool)
            catok = np.zeros(0, dtype=bool)
        return dict(D=D, fx=fx, fz=fz, psi=psi, ok=ok, nf=nf, rows=len(rows), lam=lam, syn0=np.asarray(syn0),
                    catok=np.asarray(catok))

    def syndromes(self, s, D):
        synd = self.m[s].syndromes(D)
        if self.m[s].flag_cols:
            synd[:, self.m[s].flag_cols] = 0
        return synd

    def decode(self, sh, only=None):
        D = sh['D']
        sel = np.arange(D.shape[0]) if only is None else np.flatnonzero(only)
        out = {}
        for s in 'XZ':
            synd = self.syndromes(s, D[sel])
            pred, gap, sols = self.dec[s].decode(synd)
            P = np.zeros(D.shape[0], dtype=np.uint8)
            G = np.zeros(D.shape[0])
            SO = [None] * D.shape[0]
            P[sel] = pred
            G[sel] = gap
            for i, j in enumerate(sel):
                SO[j] = sols[i]
            out[s] = (P, G, SO, synd)
        a = (sh['fx'][:, self.zbar_pos].sum(axis=1) % 2) ^ out['X'][0]
        b = (sh['fz'][:, self.xbar_pos].sum(axis=1) % 2) ^ out['Z'][0]
        F = fidelity(sh['psi'], a, b) if len(a) else np.zeros(0)
        return dict(a=a, b=b, F=F, gX=out['X'][1], gZ=out['Z'][1], solX=out['X'][2], solZ=out['Z'][2],
                    sel=sel, syndX=out['X'][3], syndZ=out['Z'][3])
