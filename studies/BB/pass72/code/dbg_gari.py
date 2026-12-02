"""check: gari_full + l_dz reproduces the original batched GARI function's observable predictions"""
import sys, ctypes, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
from mirror72 import JointMirror
from gari72 import Gari
z = np.load('@QCAT_ROOT@/studies/BB/pass72/tmp/dev_sd6_1e3.npz')
M = JointMirror('@QCAT_ROOT@/studies/BB/pass72/tmp/var/chk_SD6_0.001.pir', 9e-5)
syn = np.unpackbits(z['syn'], axis=1)[:, :M.nd][:300]
for j, typ in ((0, M.typ), (1, 1 - M.typ)):
    G = Gari(M.dem(), typ, j)
    p, it, nc, w = G.decode(syn)
    GM = G.M
    lib = ctypes.CDLL('@QCAT_ROOT@/studies/BB/decoders/code/gari_hbplib.so')
    f = lib.ldpc_dec_msaa_quantum_serial_big_matrix_c_ensemble_batched_ler
    P = ctypes.POINTER
    f.argtypes = [P(ctypes.c_double), P(ctypes.c_double), ctypes.c_int, ctypes.c_int, ctypes.c_int, P(ctypes.c_int), ctypes.c_int, ctypes.c_int, P(ctypes.c_int), ctypes.c_int, ctypes.c_int, ctypes.c_double, P(ctypes.c_int8), ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_char, ctypes.c_int, ctypes.c_int, ctypes.c_int, ctypes.c_int, P(ctypes.c_int8), ctypes.c_int, ctypes.c_int, P(ctypes.c_int8), ctypes.c_int, ctypes.c_int, P(ctypes.c_int8), P(ctypes.c_int)]
    b = syn.shape[0]
    bs = np.ones((b, GM.shape['R']), dtype=np.int8)
    bs[:, :GM.shape['mx']] = 1 - 2 * syn[:, GM.xr].astype(np.int8)
    bs[:, GM.shape['mx']:GM.shape['m']] = 1 - 2 * syn[:, GM.zr].astype(np.int8)
    bs = np.ascontiguousarray(bs)
    dz = np.ascontiguousarray(GM.dz, dtype=np.int8); ldz = np.ascontiguousarray(GM.l_dz, dtype=np.int8)
    out = np.zeros((b, GM.k), dtype=np.int8); its = np.zeros(b, dtype=np.int32)
    f(G._llr.ctypes.data_as(P(ctypes.c_double)), G._llr_ab.ctypes.data_as(P(ctypes.c_double)), b, len(G._llr), 400,
      G._Hr.ctypes.data_as(P(ctypes.c_int)), G._Hr.shape[0], G._Hr.shape[1], G._Hc.ctypes.data_as(P(ctypes.c_int)), G._Hc.shape[0], G._Hc.shape[1],
      0.9921875, bs.ctypes.data_as(P(ctypes.c_int8)), 1, GM.shape['m'], GM.shape['mx'], 2, 1, 1, 8, b'i',
      GM.shape['nx'], GM.shape['nz'], GM.shape['mx'], GM.shape['m'], dz.ctypes.data_as(P(ctypes.c_int8)), dz.shape[0], dz.shape[1],
      ldz.ctypes.data_as(P(ctypes.c_int8)), ldz.shape[0], ldz.shape[1], out.ctypes.data_as(P(ctypes.c_int8)), its.ctypes.data_as(P(ctypes.c_int)))
    print('run', j, 'shots', b, 'pred agree', int((out[:, j] == p).sum()), 'its agree', int((its == it).sum()), 'nonconv', int((nc == 0).sum()), 'obs_mismatch', GM.obs_mismatch, 'added', GM.added_x, GM.added_z)
