"""The production pass decoders of sets 3a and 3b, applicable to any detector matrix (agent G3).

Line for line the logic of @QCAT_ROOT@/root/tmp/claude-0/scratch/t60t.py (set 3b: X sector LiftGap2 with window marks and witness
constraints, Z sector LiftGap2 plus the per-shot catalyst transients of post/liftgap_t.py, the output's Z decision
= matching xor the transient change of the LiftGap2 decision) and t60b.py (set 3a: no transients, Z decision from
matching, Z gap from LiftGap2), with the policy tl2s of post/soft.py (catalyst side post-selected).  The transient
frequencies are fitted once per chunk on the catalyst detectors of all catalyst-accepted shots, as t60t does.

    A, sh = load_pass(pir, jsonl, q)                  # SoftAnalyzer and the loaded shots (D, fx, fz, psi, ok)
    P = PassDecoder(A, pir, q, kind, D_fit=sh['D'][sh['ok']])
    r = P.decode(D_rows, fx_rows, fz_rows, psi_rows) # dict(pX, pZ, gX, gZ, pwX, pwZ, F, a, b)
"""
import numpy as np

import common  # noqa: F401  (sets sys.path)
from post.soft import SoftAnalyzer
from post.liftgap import LiftGap2
from post.mirror import decode_gap
from post.decoders import fidelity


def make_analyzer(pir, q):
    return SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=q, rej_mode='mark')


def load_pass(pir, jsonl, q, A=None):
    A = A or make_analyzer(pir, q)
    sh = A.load(jsonl)
    return A, sh


class PassDecoder:
    def __init__(self, A, pir, q, kind, D_fit=None, lgZ=None):
        assert kind in ('t60t', 't60b')
        self.A, self.pir, self.q, self.kind = A, pir, q, kind
        self.mX, self.mZ = A.m['X'], A.m['Z']
        self.lgX = self.mX.ilp
        self.lgZ = lgZ if lgZ is not None else LiftGap2(self.mZ, drop_dets=self.mZ.flag_cols)
        self.TE = None
        self.D_fit = D_fit

    def _te(self):
        if self.TE is None and self.kind == 't60t':
            from post.liftgap_t import TransientExtras
            self.TE = TransientExtras(self.pir, self.lgZ, self.mZ, self.q, kappa=0.2, scale=1.0)
            self.TE.fit(self.D_fit)
        return self.TE

    def decode_x(self, D):
        """X sector only: (pX, gX, pwX) exactly as decode()."""
        mX = self.mX
        S = D.shape[0]
        if not S:
            return np.zeros(0, np.uint8), np.zeros(0), np.zeros(0)
        sx = mX.syndromes(D)
        if mX.flag_cols:
            sx[:, mX.flag_cols] = 0
        pX, gX = self.lgX.decode(sx)
        _, pwX = self.lgX.soft_decode(mX.syndromes(D))
        return np.asarray(pX, np.uint8), np.asarray(gX, float), np.asarray(pwX, float)

    def decode(self, D, fx, fz, psi):
        A, mX, mZ = self.A, self.mX, self.mZ
        S = D.shape[0]
        out = {}
        # X sector: SoftAnalyzer.decode path (flags zeroed, LiftGap2.decode) and the soft posterior of t60*.py
        sx = mX.syndromes(D)
        if mX.flag_cols:
            sx[:, mX.flag_cols] = 0
        pX, gX = self.lgX.decode(sx) if S else (np.zeros(0, np.uint8), np.zeros(0))
        _, pwX = self.lgX.soft_decode(mX.syndromes(D)) if S else (None, np.zeros(0))
        # Z sector: matching decision of SoftAnalyzer.decode
        sz = mZ.syndromes(D)
        if mZ.flag_cols:
            sz[:, mZ.flag_cols] = 0
        pZm, gZm = decode_gap(mZ, sz) if S else (np.zeros(0, np.uint8), np.zeros(0))
        sZ = mZ.syndromes(D)
        if self.kind == 't60t':
            from post.liftgap_t import decode_with_extras, rows_for
            _, pwZ0 = self.lgZ.soft_decode(sZ) if S else (None, np.zeros(0))
            pZ0, gZ0 = self.lgZ.decode(sZ) if S else (np.zeros(0, np.uint8), np.zeros(0))
            TE = self._te()
            exs = [TE.extras(D[i]) for i in range(S)]
            Xz = rows_for(self.lgZ, sZ)
            if S:
                pZt, gZ, pwZ = decode_with_extras(self.lgZ, Xz, exs)
            else:
                pZt, gZ, pwZ = np.zeros(0, np.uint8), np.zeros(0), np.zeros(0)
            pZ = (pZm ^ pZ0 ^ pZt).astype(np.uint8)
            out.update(gZ0=gZ0, pwZ0=pwZ0, ncat=np.array([1 if e else 0 for e in exs], dtype=np.uint8))
        else:
            _, pwZ = self.lgZ.soft_decode(sZ) if S else (None, np.zeros(0))
            pZl, gZ = self.lgZ.decode(sZ) if S else (np.zeros(0, np.uint8), np.zeros(0))
            pZ = pZm.astype(np.uint8)
        a = ((fx[:, A.zbar_pos].sum(axis=1) % 2) ^ pX).astype(np.uint8)
        b = ((fz[:, A.xbar_pos].sum(axis=1) % 2) ^ pZ).astype(np.uint8)
        F = fidelity(psi, a, b) if S else np.zeros(0)
        out.update(pX=np.asarray(pX, np.uint8), pZ=pZ, gX=np.asarray(gX, float), gZ=np.asarray(gZ, float),
                   pwX=np.asarray(pwX, float), pwZ=np.asarray(pwZ, float), a=a, b=b, F=F, gZm=gZm)
        return out


def production_decode(A, sh, pir, q, kind):
    """The production decode of a whole chunk (all catalyst-accepted shots); idx = their positions."""
    ok = sh['ok']
    idx = np.flatnonzero(ok)
    P = PassDecoder(A, pir, q, kind, D_fit=sh['D'][idx])
    r = P.decode(sh['D'][idx], sh['fx'][idx], sh['fz'][idx], sh['psi'][idx])
    r['idx'] = idx
    return r
