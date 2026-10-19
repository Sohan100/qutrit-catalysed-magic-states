import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C, passdec, sample, g3run, xsplit
from post.liftgap import INF
name, noise, p, ci = 'dev17l', 'SI1000', '0.001', 0
tag, nt, npz, q = C.chunks(name, noise, p)[ci]
P = g3run.Point(name, noise, p, float(q))
oi, G, A = P.oi, P.G, P.A
jl, tmp = C.plain_jsonl(tag)
try:
    A, sh = passdec.load_pass(P.pir, jl, P.q, A=A)
finally:
    if tmp: os.remove(jl)
idx = np.flatnonzero(sh['ok'])[:2000]; D = sh['D'][idx]; fx, fz = sh['fx'][idx], sh['fz'][idx]
mZ, mX = oi.m_last(D, fx, fz)
det, obs = sample.sample_growth(G, fx, fz, C.seed_of(tag) * 7 + 1)
I = sample.apply_refs(G, det, mZ, mX)
IM = P.IM['X']; m = A.m['X']; lg = m.ilp
msyn = m.syndromes(D)
if m.flag_cols: msyn[:, m.flag_cols] = 0
gsyn = I[:, IM.sel].copy(); iv = gsyn[:, IM.g_cols].copy(); msyn[:, IM.final_cols] = iv; gsyn[:, IM.g_cols] = 0
uX = IM.infer(msyn, gsyn)
mg, sel = P.GD['X']
cols = list(lg.regs) + [lg.lam]
zpl = oi.zplaq
gz = G.zplaq
def parts(i, J):
    row = msyn[i].copy(); row[IM.final_cols] = iv[i] ^ J
    wp = lg.weights(row[cols])
    gs = I[i, sel].copy(); gs[IM.g_cols] = J
    X = np.zeros((1, mg.gap_nd + 1), dtype=np.uint8); X[0, :mg.gap_nd] = gs
    _, w0 = mg.gap_decoder.decode_batch(X, return_weights=True); X[0, -1] = 1
    _, w1 = mg.gap_decoder.decode_batch(X, return_weights=True)
    sT = int(gs.astype(int) @ mg.gap_T.astype(int) % 2)
    wg = (w0[0], w1[0]) if sT == 0 else (w1[0], w0[0])
    return wp, wg, np.flatnonzero(row[lg.regs]).tolist(), [ (G.dets[sel[k]]['round'], G.dets[sel[k]]['check'], G.dets[sel[k]]['kind']) for k in np.flatnonzero(gs)]
for i, t in ((11, 22), (18, 20), (35, 22)):
    print('shot', i, 'flip', t, 'S check', t, 'plaquette', (zpl[t]['i'], zpl[t]['j']), 'supp', zpl[t]['supp'])
    for lab, J in (('u', uX[i]), ('u^e_t', uX[i] ^ np.eye(IM.K, dtype=np.uint8)[t])):
        wp, wg, pf, gf = parts(i, J)
        print('  %s: pass w(O=0,1) = %.2f %.2f  growth w = %.2f %.2f   pass fired nodes %s' % (lab, wp[0], wp[1], wg[0], wg[1], pf))
        print('      growth fired (round, check, kind):', gf)
