"""GARI-NMS-8 on the joint mirror DEM of the pass, for both observables of the magic-state qubit.

GARI decodes the full DEM (both detector types) in one big matrix (studies/BB/decoders/code/gari_adapter.py,
GariMatrices, used unchanged), but its early stopping checks only the rows of one detector type, the one whose
mechanisms carry the observables it reads (the C core checks rows [mx, m), the "Z" detectors, and reads the
observables of the abstract "Z" block).  The benchmark ran the X-basis memory by swapping the detector roles.  We do
the same per observable:

  run 0: roles as in the mirror (Z-type detectors, which see X errors, are GARI's "Z" rows) -> observable 0;
  run 1: roles swapped (X-type detectors are GARI's "Z" rows) -> observable 1.

Each run is a full joint decode of every detector.  The C core is studies/BB/decoders/code/gari_hbp_nodebug.c with one
added entry point (code/gari72.c, gari_full) that returns the whole error vector of the selected member; we read the
observable from its abstract block with GariMatrices.l_dz, exactly as the original function does, and keep the
number of converged members and the selected member's abstract weight as free features.  Settings of the
benchmark's GARI-NMS-8: 400 iterations, normalisation 0.9921875, random seed 1, prior type 0, custom schedule 2,
early stopping, iteration-based member selection, 8 members.

    G = GariJoint(dem, typ)                 # typ: 1 = X-type detector (sees Z errors)
    out = G.decode(syn)                     # dict pred (S, 2), its (S, 2), nconv (S, 2), wab (S, 2)
"""
import ctypes
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
DEC = '@QCAT_ROOT@/studies/BB/decoders/code'
if DEC not in sys.path:
    sys.path.insert(0, DEC)
from gari_adapter import GariMatrices  # noqa: E402

LIB = os.path.join(HERE, 'libgari72.so')


class Gari:
    def __init__(self, dem, typ, obs, ens=8, Nloop=400, alpha=0.9921875, seed=1, schedule=2):
        """typ: GARI roles (1 = rows of GARI's X block); obs: observable read from the abstract Z block."""
        self.M = M = GariMatrices(dem, np.asarray(typ))
        self.obs = obs
        self.N = M.shape['N']
        self.nx, self.nz = M.shape['nx'], M.shape['nz']
        self.Nloop, self.alpha, self.rs, self.cs, self.ens = Nloop, alpha, seed, schedule, ens
        self.settings = dict(Nloop=Nloop, alpha=alpha, random_seed=seed, prior_type=0, custom_schedule=schedule,
                             early_stopping=1, ensemble=ens, selection='i', added_x=M.added_x, added_z=M.added_z,
                             obs_mismatch=M.obs_mismatch, **M.shape)
        lib = ctypes.CDLL(LIB)
        f = lib.gari_full
        P = ctypes.POINTER
        f.argtypes = [P(ctypes.c_double), P(ctypes.c_double), ctypes.c_int, ctypes.c_int, ctypes.c_int,
                      P(ctypes.c_int), ctypes.c_int, ctypes.c_int,
                      P(ctypes.c_int), ctypes.c_int, ctypes.c_int,
                      ctypes.c_double, P(ctypes.c_int8),
                      ctypes.c_int, ctypes.c_int, ctypes.c_int,
                      ctypes.c_int, ctypes.c_int,
                      ctypes.c_int, ctypes.c_char, ctypes.c_int, ctypes.c_int,
                      P(ctypes.c_int8), P(ctypes.c_int), P(ctypes.c_int)]
        f.restype = None
        self.f = f
        self._llr = np.ascontiguousarray(M.llr, dtype=np.float64)
        self._llr_ab = np.ascontiguousarray(M.llr_ab, dtype=np.float64)
        self._Hr = np.ascontiguousarray(M.Hrows, dtype=np.int32)
        self._Hc = np.ascontiguousarray(M.Hcols, dtype=np.int32)
        self.ldz = np.asarray(M.l_dz[obs], dtype=np.int64)

    def decode(self, dets):
        """dets (b, nd) uint8 -> (observable prediction, iterations, converged members, abstract weight)."""
        M = self.M
        dets = np.asarray(dets, dtype=np.uint8)
        b = dets.shape[0]
        syn = np.ones((b, M.shape['R']), dtype=np.int8)
        syn[:, :M.shape['mx']] = 1 - 2 * dets[:, M.xr].astype(np.int8)
        syn[:, M.shape['mx']:M.shape['m']] = 1 - 2 * dets[:, M.zr].astype(np.int8)
        syn = np.ascontiguousarray(syn)
        err = np.zeros((b, self.N), dtype=np.int8)
        its = np.zeros(b, dtype=np.int32)
        nconv = np.zeros(b, dtype=np.int32)
        P = ctypes.POINTER
        self.f(self._llr.ctypes.data_as(P(ctypes.c_double)), self._llr_ab.ctypes.data_as(P(ctypes.c_double)),
               b, self.N, self.Nloop,
               self._Hr.ctypes.data_as(P(ctypes.c_int)), self._Hr.shape[0], self._Hr.shape[1],
               self._Hc.ctypes.data_as(P(ctypes.c_int)), self._Hc.shape[0], self._Hc.shape[1],
               self.alpha, syn.ctypes.data_as(P(ctypes.c_int8)),
               self.rs, M.shape['m'], M.shape['mx'], self.cs, 1,
               self.ens, b'i', self.nx, self.nz,
               err.ctypes.data_as(P(ctypes.c_int8)), its.ctypes.data_as(P(ctypes.c_int)),
               nconv.ctypes.data_as(P(ctypes.c_int)))
        ez = err[:, self.nx:self.nx + self.nz].astype(np.int64)
        pred = ((ez @ self.ldz) % 2).astype(np.uint8)
        wab = ez @ self._llr_ab[self.nx:self.nx + self.nz] + \
            err[:, :self.nx].astype(np.int64) @ self._llr_ab[:self.nx]
        return pred, its, nconv, wab


class GariJoint:
    def __init__(self, dem, typ, **kw):
        typ = np.asarray(typ)
        self.g = [Gari(dem, typ, 0, **kw), Gari(dem, 1 - typ, 1, **kw)]
        self.settings = dict(run0=self.g[0].settings, run1=self.g[1].settings)

    def decode(self, dets, chunk=512):
        dets = np.asarray(dets, dtype=np.uint8)
        S = dets.shape[0]
        out = dict(pred=np.zeros((S, 2), dtype=np.uint8), its=np.zeros((S, 2), dtype=np.int32),
                   nconv=np.zeros((S, 2), dtype=np.int32), wab=np.zeros((S, 2)))
        for a in range(0, S, chunk):
            for j in (0, 1):
                p, it, nc, w = self.g[j].decode(dets[a:a + chunk])
                out['pred'][a:a + chunk, j] = p
                out['its'][a:a + chunk, j] = it
                out['nconv'][a:a + chunk, j] = nc
                out['wab'][a:a + chunk, j] = w
        return out
