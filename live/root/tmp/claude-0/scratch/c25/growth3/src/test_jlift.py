"""JLift checks: (v1) pass alone vs production LiftGap2; (v2) growth alone vs matching with the boundary trick;
(v3) joint Z sector vs joint matching.   python3 test_jlift.py dev17l SI1000 0.001 chunk nshots"""
import os, sys, time, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C, passdec, growth, sample, interface, jlift, joint
from post.mirror import decode_gap, make_gap_matching
from post.soft import pir_det_tags
import g3run
name, noise, p, ci, nsh = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
pir = C.pir_path(name, noise, p)
tag, nt, npz, q = C.chunks(name, noise, p)[ci]
q = float(q)
oi = C.OuterInfo(pir)
G = growth.Growth(oi.R, oi.C, 15, 5, noise, float(p))
jl, tmp = C.plain_jsonl(tag)
try:
    A, sh = passdec.load_pass(pir, jl, q)
finally:
    if tmp: os.remove(jl)
idx = np.flatnonzero(sh['ok'])[:nsh]
D = sh['D'][idx]; fx, fz = sh['fx'][idx], sh['fz'][idx]
tags = pir_det_tags(pir)
res = {}
# v1: pass alone X
mX = A.m['X']
wit = [j for j, src in enumerate(mX.det_src) if src[0] == 'pir' and ('WIT' in tags[src[1]] or 'CPF' in tags[src[1]])]
t0 = time.time()
J1 = jlift.JLift(mirror=mX, drop_dets=mX.flag_cols, constraint_dets=wit)
print('v1 build %.1fs' % (time.time() - t0), J1.notes, flush=True)
sx = mX.syndromes(D)
if mX.flag_cols: sx[:, mX.flag_cols] = 0
t0 = time.time()
p1, g1 = J1.decode(sx)
t1 = time.time()
p0, g0 = mX.ilp.decode(sx)
print('v1: %d shots in %.1fs (LiftGap2 %.1fs); pred differ %d; |gap diff|>0.01 dB: %d; max diff %.3g; overflow %d/%d; stats %s' % (
    len(idx), t1 - t0, time.time() - t1, (p1 != p0).sum(), (np.abs(g1 - g0) > 0.01).sum(), np.abs(g1 - g0).max(), J1.n_overflow, mX.ilp.__dict__.get('n_overflow', 0), J1.stats), flush=True)
res['v1'] = dict(n=len(idx), pred_diff=int((p1 != p0).sum()), gap_diff=int((np.abs(g1 - g0) > 0.01).sum()))
# v2: growth alone, both sectors
z = np.zeros((nsh, oi.R * oi.C), dtype=np.uint8)
det, obs = sample.sample_growth(G, z, z, 99)
for sec, k in (('X', 0), ('Z', 1)):
    circ, sel = G.standalone_circuit(sec)
    t0 = time.time()
    J2 = jlift.JLift(gcirc=circ)
    tb = time.time() - t0
    m = g3run._gapm(circ)
    t0 = time.time()
    p2, g2 = J2.decode(det[:, sel])
    t1 = time.time()
    pm, gm = decode_gap(m, det[:, sel])
    print('v2 %s: build %.1fs; %d shots JLift %.1fs matching %.2fs; pred differ %d; |gap diff|>0.01 dB: %d (>1 dB: %d); max %.3g; fails jlift %d matching %d; overflow %d; stats %s' % (
        sec, tb, nsh, t1 - t0, time.time() - t1, (p2 != pm).sum(), (np.abs(g2 - gm) > 0.01).sum(), (np.abs(g2 - gm) > 1).sum(), np.abs(g2 - gm).max(),
        (p2 != obs[:, k]).sum(), (pm != obs[:, k]).sum(), J2.n_overflow, J2.stats), flush=True)
    bad = np.flatnonzero(np.abs(g2 - gm) > 0.01)[:5]
    for i in bad: print('    shot %d jlift %.2f matching %.2f fired %d' % (i, g2[i], gm[i], det[i, sel].sum()))
    res['v2' + sec] = dict(pred_diff=int((p2 != pm).sum()), gap_diff=int((np.abs(g2 - gm) > 0.01).sum()))
json.dump(res, open(C.G3 + '/val/test_jlift_%s.json' % name, 'w'), indent=1)
