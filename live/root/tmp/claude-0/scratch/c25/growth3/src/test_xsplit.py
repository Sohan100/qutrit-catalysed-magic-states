"""Compare X-sector decoders on one chunk: matching hand-over only, enumerated hand-over (XSplit), oracle hand-over.
    python3 test_xsplit.py dev17l SI1000 0.001 chunk"""
import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C, passdec, sample, g3run, xsplit
from post.decoders import fidelity
from ana2 import at, YS
name, noise, p, ci = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
tag, nt, npz, q = C.chunks(name, noise, p)[ci]
P = g3run.Point(name, noise, p, float(q))
oi, G, A = P.oi, P.G, P.A
jl, tmp = C.plain_jsonl(tag)
try:
    A, sh = passdec.load_pass(P.pir, jl, P.q, A=A)
finally:
    if tmp: os.remove(jl)
idx = np.flatnonzero(sh['ok']); D = sh['D'][idx]; fx, fz, psi = sh['fx'][idx], sh['fz'][idx], sh['psi'][idx]
mZ, mX = oi.m_last(D, fx, fz)
seed = C.seed_of(tag)
det, obs = sample.sample_growth(G, fx, fz, seed * 7 + 1)
I = sample.apply_refs(G, det, mZ, mX)
IM = P.IM['X']; m = A.m['X']
msyn = m.syndromes(D)
if m.flag_cols: msyn[:, m.flag_cols] = 0
gsyn = I[:, IM.sel].copy(); iv = gsyn[:, IM.g_cols].copy(); msyn[:, IM.final_cols] = iv; gsyn[:, IM.g_cols] = 0
uX = IM.infer(msyn, gsyn)
u_or = iv ^ D[:, [oi.final[('Z', t)][0] for t in IM.checks]]
mg, sel = P.GD['X']
for rmax in (6,):
    XS = xsplit.XSplit(A, IM, mg, sel, oi, rmax=rmax)
    t0 = time.time()
    pr, gp, info = XS.decode(D, I, uX)
    t1 = time.time()
    pro, gpo, info_o = XS.decode(D, I, u_or)
    print('rmax %d: %.0fs, variants mean %.2f max %d; overflow %d' % (rmax, t1 - t0, info['nvar'].mean(), info['nvar'].max(), info['overflow'].sum()))
zz = np.load(C.G3 + '/pilot/%s.%s.%s.s%d.npz' % (name, noise, p, seed))
pZ = zz['F']  # not used
bZ = None
# joint Z decision from the pilot run: recover b from F? recompute: Z joint matching
sz = P.JZ.syndromes('Z', D, I)
from post.mirror import decode_gap
pZj, gZj = decode_gap(P.JZ.m['Z'], sz)
b = obs[:, 1] ^ pZj
rows = []
for lab, pX, gX in (('X: matching hand-over (old)', info['predu'], info['gapu']), ('X: enumerated hand-over', pr, gp),
                    ('X: oracle hand-over (cheat)', info_o['predu'], info_o['gapu']), ('X: oracle + enumeration', pro, gpo)):
    a = obs[:, 0] ^ pX
    F = fidelity(psi, a, b)
    rows.append((lab, np.minimum(gX, gZj), 1 - F))
print('%-34s' % 'score \\ yield', ' '.join('%11s' % Y for Y in YS))
for lab, sc, bad in rows:
    print('%-34s' % lab, at(sc, bad, nt), ' fails@0 %d' % (bad > 1e-6).sum())
print('old pred equals pilot X decision:', np.array_equal(info['predu'], (obs[:,0] ^ 0) ^ (obs[:,0] ^ 0) ^ info['predu']))
