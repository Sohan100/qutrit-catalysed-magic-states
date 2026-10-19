"""Diagnose X-sector failures of the factorized decoder on one chunk: oracle hand-over (true ideal-round values)
vs inferred hand-over.   python3 diag_x.py dev17l SI1000 0.001 chunk"""
import os, sys, time, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C, passdec, growth, sample, g3run
from post.mirror import decode_gap
from post.decoders import fidelity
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
dfin_true = D[:, [oi.final[('Z', t)][0] for t in IM.checks]]          # oracle F (ideal round)
u_or = iv ^ dfin_true                                                   # oracle growth-side values
PD = passdec.PassDecoder(A, P.pir, P.q, P.kind, D_fit=D)
mg, sel = P.GD['X']
res = {}
for lab, u in (('inferred', uX), ('oracle', u_or)):
    Dp = D.copy()
    for k, t in enumerate(IM.checks):
        Dp[:, oi.final[('Z', t)][0]] = iv[:, k] ^ u[:, k]
    pXp, gXp, _ = PD.decode_x(Dp)
    gs = I[:, sel].copy(); gs[:, IM.g_cols] = u
    pXg, gXg = decode_gap(mg, gs)
    a = obs[:, 0] ^ pXp ^ pXg
    # X failure: compare a with the oracle-free truth: the X failure indicator is a xor (correct a); use F with b chosen ideal
    res[lab] = dict(a=a, g=np.minimum(gXp, gXg), gp=gXp, gg=gXg)
# the X-part correctness: with the pass-only production X decision a0 (correct up to pass failures), compare
z = np.load(npz)
a_or, a_in = res['oracle']['a'], res['inferred']['a']
print('shots %d; X decisions differ between oracle and inferred hand-over: %d; u differs: %d' % (len(idx), (a_or != a_in).sum(), (uX != u_or).any(axis=1).sum()))
for lab in ('oracle', 'inferred'):
    r = res[lab]
    # X-type failure indicator: fidelity with b = an ideal Z decision is not available; use psi class: a wrong <=> F(a, b_true) differs.
    # Use the joint npz F classes: F with this a and the joint Z decision from the pilot run
    zz = np.load(C.G3 + '/pilot/%s.%s.%s.s%d.npz' % (name, noise, p, seed))
    bj = None
    Fx = fidelity(psi, r['a'], (obs[:, 1] ^ 0))  # placeholder
    # a X-failure: a differs from the oracle-correct value; define correct a by majority of nothing... use F classes below
    fails = []
    print(lab)
for i in np.argsort(-res['inferred']['g'])[:0]:
    pass
# rank by inferred gap: X failures = shots where a_in disagrees with the a that gives F == F with oracle when oracle is right
zz = np.load(C.G3 + '/pilot/%s.%s.%s.s%d.npz' % (name, noise, p, seed))
Fj = zz['F']
bad = 1 - Fj > 1e-6
xt = bad & (np.abs(Fj - 0.25) < 0.02)
print('joint X-type failures %d; of them, oracle hand-over gives a different X decision: %d' % (xt.sum(), (xt & (a_or != a_in)).sum()))
for i in np.flatnonzero(xt)[np.argsort(-zz['gX'][xt])][:12]:
    print('  gX %.1f (p %.1f g %.1f) | oracle: gX %.1f (p %.1f g %.1f) same decision %s | u inf %s u or %s' % (
        zz['gX'][i], res['inferred']['gp'][i], res['inferred']['gg'][i], res['oracle']['g'][i], res['oracle']['gp'][i], res['oracle']['gg'][i],
        a_or[i] == a_in[i], np.flatnonzero(uX[i]).tolist(), np.flatnonzero(u_or[i]).tolist()))
