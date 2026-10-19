import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C, passdec, sample, g3run, xsplit
from post.mirror import decode_gap
from post.liftgap import LiftGap2
name, noise, p, ci, nsh = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
tag, nt, npz, q = C.chunks(name, noise, p)[ci]
P = g3run.Point(name, noise, p, float(q))
oi, G, A = P.oi, P.G, P.A
jl, tmp = C.plain_jsonl(tag)
try:
    A, sh = passdec.load_pass(P.pir, jl, P.q, A=A)
finally:
    if tmp: os.remove(jl)
idx = np.flatnonzero(sh['ok'])[:nsh]; D = sh['D'][idx]; fx, fz = sh['fx'][idx], sh['fz'][idx]
mZ, mX = oi.m_last(D, fx, fz)
det, obs = sample.sample_growth(G, fx, fz, C.seed_of(tag) * 7 + 1)
I = sample.apply_refs(G, det, mZ, mX)
IM = P.IM['Z']; m = A.m['Z']
lgZ = LiftGap2(m, drop_dets=m.flag_cols)
msyn = m.syndromes(D)
if m.flag_cols: msyn[:, m.flag_cols] = 0
gsyn = I[:, IM.sel].copy(); iv = gsyn[:, IM.g_cols].copy(); msyn[:, IM.final_cols] = iv; gsyn[:, IM.g_cols] = 0
uZ = IM.infer(msyn, gsyn)
mg, sel = P.GD['Z']
sz = P.JZ.syndromes('Z', D, I)
pj, gj = decode_gap(P.JZ.m['Z'], sz)
for lab, mode, rset in (('u only', 'all', 'none'), ('R-all', 'all', 'defects'), ('single-all', 'single', 'all')):
    XS = xsplit.XSplit(A, IM, mg, sel, oi, mode=mode, rset=('defects' if rset == 'none' else rset), sector='Z', lg=lgZ)
    if rset == 'none':
        XS.rmax = 0
    t0 = time.process_time()
    px, gx, info = XS.decode(D, I, uZ)
    if rset == 'none':
        px, gx = info['predu'], info['gapu']
    d = gx - gj
    print('Z %-10s (%.1fs): vs exact joint matching: pred differ %d; higher by >1 dB %d (>5 dB %d), lower by >1 dB %d (>5 dB %d)' % (
        lab, time.process_time() - t0, (px != pj).sum(), (d > 1).sum(), (d > 5).sum(), (d < -1).sum(), (d < -5).sum()), flush=True)
