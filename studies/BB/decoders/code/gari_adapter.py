"""Adapter that runs the GARI-NMS decoder (astra-decoders/gari-nms, Apache-2.0, commit 6380d52) on our DEMs.

The C core (my_decoders/hbp_decoder_v2.c) is used unchanged except that the per-call "DEBUG: Memory validation"
printf is commented out (gari_hbp_nodebug.c, built into gari_hbplib.so).  The Python side of the original repo
builds its own circuits and uses dense O(n^2) column matching, so we rebuild its GARI matrices here with sparse
hashing.  The construction follows helper_functions.det_and_err_encoding:

  * the full DEM (X and Z detectors, decompose_errors=False) has check matrix h (m x n); X-type detector rows hx
    (detect Z errors), Z-type rows hz (detect X errors);
  * columns seen only by hx are Z-type mechanisms (dx), only by hz are X-type (dz), by both are Y-type;
  * big matrix columns: [abstract X (nx) | abstract Z (nz) | real mechanisms (x-only, z-only, y)], rows:
    [hx rows on the abstract X block | hz rows on the abstract Z block | one parity row per abstract column that
    ties it to the real mechanisms whose X (or Z) part has that detector pattern];
  * priors: abstract columns get LLR 0 (prior type 0 of the paper), real columns their DEM priors.
One deviation: the original maps the X (Z) part of a Y mechanism onto an existing x-only (z-only) column and
silently writes to a wrong row when no such column exists.  We add a new abstract column in that case and
report how many were added.

The decoder returns the predicted flips of the Z-memory observables, l_dz applied to the abstract Z block, and
the iteration count of the selected ensemble member (Nloop if no member converged, in which case the C core
returns the trivial correction).  Settings from the paper's data files: 400 iterations, normalisation
0.9921875, random seed 1, prior type 0, custom schedule 2, early stopping, iteration-based member selection,
24 members under uniform noise and 48 under SI1000.
"""
import sys
sys.dont_write_bytecode = True
import ctypes
import os
import numpy as np
import scipy.sparse as sp

D = '@QCAT_ROOT@/studies/BB/decoders'
LIB = os.path.join(D, 'code', 'gari_hbplib.so')


def dem_matrices(dem):
    rows, cols, lrows, lcols, pri = [], [], [], [], []
    j = 0
    for inst in dem.flattened():
        if inst.type != 'error':
            continue
        dets, obs = [], []
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets.append(t.val)
            elif t.is_logical_observable_id():
                obs.append(t.val)
        if not dets:
            continue
        rows += dets
        cols += [j] * len(dets)
        lrows += obs
        lcols += [j] * len(obs)
        pri.append(inst.args_copy()[0])
        j += 1
    H = sp.csc_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)), shape=(dem.num_detectors, j))
    L = sp.csc_matrix((np.ones(len(lrows), dtype=np.uint8), (lrows, lcols)), shape=(dem.num_observables, j))
    H.sum_duplicates()
    H.data %= 2
    H.eliminate_zeros()
    return H, np.array(pri), L


def _pad_lists(lists):
    w = max(len(x) for x in lists)
    out = np.zeros((len(lists), w), dtype=np.int32)
    for i, x in enumerate(lists):
        out[i, :len(x)] = np.asarray(x, dtype=np.int32) + 1
    return out


class GariMatrices:
    def __init__(self, full_dem, typ):
        H, pri, L = dem_matrices(full_dem)
        self.k = L.shape[0]
        xr = np.flatnonzero(typ == 1)
        zr = np.flatnonzero(typ == 0)
        self.xr, self.zr = xr, zr
        hx = H[xr, :].tocsc()
        hz = H[zr, :].tocsc()
        nnx = np.diff(hx.indptr)
        nnz = np.diff(hz.indptr)
        i_x = np.flatnonzero((nnx > 0) & (nnz == 0))
        i_z = np.flatnonzero((nnz > 0) & (nnx == 0))
        i_y = np.flatnonzero((nnx > 0) & (nnz > 0))
        assert len(i_x) + len(i_z) + len(i_y) == H.shape[1]

        def key(M, j):
            return M.indices[M.indptr[j]:M.indptr[j + 1]].tobytes()

        def colrows(M, j):
            return M.indices[M.indptr[j]:M.indptr[j + 1]]

        xkey = {key(hx, j): a for a, j in enumerate(i_x)}
        zkey = {key(hz, j): b for b, j in enumerate(i_z)}
        ab_x_rows = [colrows(hx, j) for j in i_x]      # detector pattern (within hx) of each abstract X column
        ab_z_rows = [colrows(hz, j) for j in i_z]
        lz = [L[:, j].indices for j in i_z]           # observable effect of each abstract Z column
        y_xa, y_zb = [], []
        self.added_x = self.added_z = 0
        self.obs_mismatch = 0
        for j in i_y:
            kx = key(hx, j)
            if kx not in xkey:
                xkey[kx] = len(ab_x_rows)
                ab_x_rows.append(colrows(hx, j))
                self.added_x += 1
            kz = key(hz, j)
            if kz not in zkey:
                zkey[kz] = len(ab_z_rows)
                ab_z_rows.append(colrows(hz, j))
                lz.append(L[:, j].indices)
                self.added_z += 1
            b = zkey[kz]
            if not np.array_equal(np.sort(lz[b]), np.sort(L[:, j].indices)):
                self.obs_mismatch += 1
            y_xa.append(xkey[kx])
            y_zb.append(b)
        nx, nz = len(ab_x_rows), len(ab_z_rows)
        mx, mzz = len(xr), len(zr)
        m = mx + mzz
        real = np.concatenate([i_x, i_z, i_y])
        nreal = len(real)
        N = nx + nz + nreal
        R = m + nx + nz
        rr, cc = [], []
        for a, rows_ in enumerate(ab_x_rows):            # hx on abstract X
            rr += rows_.tolist()
            cc += [a] * len(rows_)
        for b, rows_ in enumerate(ab_z_rows):            # hz on abstract Z
            rr += (rows_ + mx).tolist()
            cc += [nx + b] * len(rows_)
        # parity rows: abstract column + real mechanisms mapping to it
        for a in range(nx):
            rr.append(m + a)
            cc.append(a)
        for b in range(nz):
            rr.append(m + nx + b)
            cc.append(nx + b)
        off = nx + nz
        for t in range(len(i_x)):                        # x-only real -> abstract X t
            rr.append(m + t)
            cc.append(off + t)
        for t in range(len(i_z)):                        # z-only real -> abstract Z t
            rr.append(m + nx + t)
            cc.append(off + len(i_x) + t)
        for t in range(len(i_y)):
            c = off + len(i_x) + len(i_z) + t
            rr += [m + y_xa[t], m + nx + y_zb[t]]
            cc += [c, c]
        B = sp.csr_matrix((np.ones(len(rr), dtype=np.int8), (rr, cc)), shape=(R, N))
        Bc = B.tocsc()
        self.Hrows = _pad_lists([B.indices[B.indptr[i]:B.indptr[i + 1]] for i in range(R)])
        self.Hcols = _pad_lists([Bc.indices[Bc.indptr[j]:Bc.indptr[j + 1]] for j in range(N)])
        pri_big = np.full(N, 0.5)
        pri_big[off:] = pri[real]
        self.llr = np.log((1 - pri_big) / pri_big)
        pab = np.zeros(nx + nz)
        for t in range(len(i_x)):
            pab[t] += pri[i_x[t]]
        for t in range(len(i_z)):
            pab[nx + t] += pri[i_z[t]]
        for t, j in enumerate(i_y):
            pab[y_xa[t]] += pri[j]
            pab[nx + y_zb[t]] += pri[j]
        pab = np.clip(pab, 1e-12, 0.5)
        self.llr_ab = np.log((1 - pab) / pab)
        dzm = np.zeros((mzz, nz), dtype=np.int8)
        for b, rows_ in enumerate(ab_z_rows):
            dzm[rows_, b] = 1
        self.dz = dzm
        ldz = np.zeros((self.k, nz), dtype=np.int8)
        for b, o in enumerate(lz):
            ldz[o, b] = 1
        self.l_dz = ldz
        self.shape = dict(m=m, n=H.shape[1], mx=mx, nx=nx, nz=nz, N=N, R=R, ny=len(i_y))


class GariDec:
    def __init__(self, stem, name):
        import stim
        from points import parse_stem, DEM
        q = parse_stem(stem)
        if name == 'gari':
            ens = 48 if q['model'] == 'SI1000' else 24
        else:
            ens = int(name[4:])
        dem = DEM(stem)
        full = stim.DetectorErrorModel.from_file(os.path.join(D, 'dem', stem + '.full.dem'))
        # the C core reads observables off the block of mechanisms seen only by the "Z" detectors, so for an
        # X-basis memory we swap the detector roles (the construction is symmetric in X and Z)
        typ = dem.typ if q['basis'] == 'Z' else 1 - dem.typ
        self.M = GariMatrices(full, typ)
        self.Nloop, self.alpha, self.rs, self.cs, self.ens = 400, 0.9921875, 1, 2, ens
        self.settings = dict(Nloop=400, alpha=0.9921875, random_seed=1, prior_type=0, custom_schedule=2,
                             early_stopping=1, ensemble=ens, selection='i', added_x=self.M.added_x,
                             added_z=self.M.added_z, obs_mismatch=self.M.obs_mismatch, **self.M.shape)
        lib = ctypes.CDLL(LIB)
        f = lib.ldpc_dec_msaa_quantum_serial_big_matrix_c_ensemble_batched_ler
        P = ctypes.POINTER
        f.argtypes = [P(ctypes.c_double), P(ctypes.c_double), ctypes.c_int, ctypes.c_int, ctypes.c_int,
                      P(ctypes.c_int), ctypes.c_int, ctypes.c_int,
                      P(ctypes.c_int), ctypes.c_int, ctypes.c_int,
                      ctypes.c_double, P(ctypes.c_int8),
                      ctypes.c_int, ctypes.c_int, ctypes.c_int,
                      ctypes.c_int, ctypes.c_int, ctypes.c_int,
                      ctypes.c_int, ctypes.c_char,
                      ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int,
                      P(ctypes.c_int8), ctypes.c_int, ctypes.c_int,
                      P(ctypes.c_int8), ctypes.c_int, ctypes.c_int,
                      P(ctypes.c_int8), P(ctypes.c_int)]
        f.restype = None
        self.f = f
        M = self.M
        self._llr = np.ascontiguousarray(M.llr, dtype=np.float64)
        self._llr_ab = np.ascontiguousarray(M.llr_ab, dtype=np.float64)
        self._Hr = np.ascontiguousarray(M.Hrows, dtype=np.int32)
        self._Hc = np.ascontiguousarray(M.Hcols, dtype=np.int32)
        self._dz = np.ascontiguousarray(M.dz, dtype=np.int8)
        self._ldz = np.ascontiguousarray(M.l_dz, dtype=np.int8)

    def decode_batch(self, dets):
        """dets: (b, n_det_full) uint8 -> (obs predictions (b, k), iterations (b,))."""
        M = self.M
        b = dets.shape[0]
        syn = np.ones((b, M.shape['R']), dtype=np.int8)
        syn[:, :M.shape['mx']] = 1 - 2 * dets[:, M.xr].astype(np.int8)
        syn[:, M.shape['mx']:M.shape['m']] = 1 - 2 * dets[:, M.zr].astype(np.int8)
        syn = np.ascontiguousarray(syn)
        out = np.zeros((b, M.k), dtype=np.int8)
        its = np.zeros(b, dtype=np.int32)
        P = ctypes.POINTER
        self.f(self._llr.ctypes.data_as(P(ctypes.c_double)), self._llr_ab.ctypes.data_as(P(ctypes.c_double)),
               b, len(self._llr), self.Nloop,
               self._Hr.ctypes.data_as(P(ctypes.c_int)), self._Hr.shape[0], self._Hr.shape[1],
               self._Hc.ctypes.data_as(P(ctypes.c_int)), self._Hc.shape[0], self._Hc.shape[1],
               self.alpha, syn.ctypes.data_as(P(ctypes.c_int8)),
               self.rs, M.shape['m'], M.shape['mx'],
               self.cs, 1, 1,
               self.ens, b'i',
               M.shape['nx'], M.shape['nz'], M.shape['mx'], M.shape['m'],
               self._dz.ctypes.data_as(P(ctypes.c_int8)), self._dz.shape[0], self._dz.shape[1],
               self._ldz.ctypes.data_as(P(ctypes.c_int8)), self._ldz.shape[0], self._ldz.shape[1],
               out.ctypes.data_as(P(ctypes.c_int8)), its.ctypes.data_as(P(ctypes.c_int)))
        return out.astype(np.uint8), its

    def decode(self, syn, dets):
        o, it = self.decode_batch(dets[None, :])
        return dict(obs=o[0], conv=bool(it[0] < self.Nloop), iters=int(it[0]))
