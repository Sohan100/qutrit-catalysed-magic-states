import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C, passdec, sample, g3run, xsplit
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
IM = P.IM['X']; m = A.m['X']
msyn = m.syndromes(D)
if m.flag_cols: msyn[:, m.flag_cols] = 0
gsyn = I[:, IM.sel].copy(); iv = gsyn[:, IM.g_cols].copy(); msyn[:, IM.final_cols] = iv; gsyn[:, IM.g_cols] = 0
uX = IM.infer(msyn, gsyn)
mg, sel = P.GD['X']
XS = xsplit.XSplit(A, IM, mg, sel, oi)
pr, gp, info = XS.decode(D, I, uX)
db = info['dist_best']
gpu = info['gapu']
lowered = gp < gpu - 0.01
print('shots %d; gap lowered by the enumeration: %d; decision changed: %d' % (len(idx), lowered.sum(), (pr != info['predu']).sum()))
for c in range(2):
    print(' class %d: Hamming distance of the best variant from u: %s' % (c, np.unique(db[:, c], return_counts=True)))
sub = lowered & (gpu > 30)
print(' among shots with gap_u > 30 dB and lowered (%d): distance of the other-class variant %s' % (sub.sum(), np.unique(np.max(db[sub], axis=1), return_counts=True)))
print(' big drops (gap_u - gap > 10 dB, gap_u>30): %d' % ((gpu - gp > 10) & (gpu > 30)).sum())
