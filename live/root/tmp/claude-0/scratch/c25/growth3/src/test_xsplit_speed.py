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
idx = np.flatnonzero(sh['ok'])[:nsh]; D = sh['D'][idx]; fx, fz, psi = sh['fx'][idx], sh['fz'][idx], sh['psi'][idx]
mZ, mX = oi.m_last(D, fx, fz)
det, obs = sample.sample_growth(G, fx, fz, 5)
I = sample.apply_refs(G, det, mZ, mX)
IM = P.IM['X']; m = A.m['X']
msyn = m.syndromes(D)
if m.flag_cols: msyn[:, m.flag_cols] = 0
gsyn = I[:, IM.sel].copy(); iv = gsyn[:, IM.g_cols].copy(); msyn[:, IM.final_cols] = iv; gsyn[:, IM.g_cols] = 0
uX = IM.infer(msyn, gsyn)
mg, sel = P.GD['X']
XS = xsplit.XSplit(A, IM, mg, sel, oi)
t0 = time.time(); c0 = time.process_time()
pr, gp, info = XS.decode(D[:200], I[:200], uX[:200])   # jit warm-up
t0 = time.time(); c0 = time.process_time()
pr, gp, info = XS.decode(D, I, uX)
print("%d shots: %.1fs wall %.1fs cpu, variants %d, evaluated %s" % (len(idx), time.time() - t0, time.process_time() - c0, info["nvar"].sum(), XS.stats))
# reference: per-variant python loop on a subset
pr2 = pr.copy()

# exactness of the skip: full enumeration vs pruned on the same shots
import xsplit as X2
XS2 = xsplit.XSplit(A, IM, mg, sel, oi)
XS2.mt = None
def full_decode(XSo, D_, I_, u_):
    # monkeypatch: evaluate everything (no skip)
    import types
    return None
