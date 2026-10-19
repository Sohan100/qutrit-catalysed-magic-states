import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C, passdec, sample, g3run, xsplit, jlift
from post.liftgap import INF
name, noise, p, ci, nsh = 'dev17l', 'SI1000', '0.001', 0, 5000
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
IM = P.IM['X']; m = A.m['X']; lg = m.ilp
msyn = m.syndromes(D)
if m.flag_cols: msyn[:, m.flag_cols] = 0
gsyn = I[:, IM.sel].copy(); iv = gsyn[:, IM.g_cols].copy(); msyn[:, IM.final_cols] = iv; gsyn[:, IM.g_cols] = 0
uX = IM.infer(msyn, gsyn)
mg, sel = P.GD['X']
circ, _ = G.standalone_circuit('X')
JG = jlift.JLift(gcirc=circ)
cols = list(lg.regs) + [lg.lam]
node_p = {int(d): i for i, d in enumerate(lg.regs)}
Fn = np.array([node_p[int(c)] for c in IM.final_cols])
Gn = np.array(IM.g_cols)
XSr = xsplit.XSplit(A, IM, mg, sel, oi, mode='all', rset='defects')
pr_r, g_r, inf_r = XSr.decode(D, I, uX)
# per shot, single flips over all t: class weights
XS1 = xsplit.XSplit(A, IM, mg, sel, oi, mode='single', rset='all')
def W_of(i, J):
    row = msyn[i].copy(); row[IM.final_cols] = iv[i] ^ J
    xr = row[cols]
    if np.count_nonzero(xr[:lg.nr]) > lg.maxn: return np.array([INF, INF])
    wp = lg.weights(xr)
    gs = I[i, sel].copy(); gs[IM.g_cols] = J
    X = np.zeros((1, mg.gap_nd + 1), dtype=np.uint8); X[0, :mg.gap_nd] = gs
    _, w0 = mg.gap_decoder.decode_batch(X, return_weights=True); X[0, -1] = 1
    _, w1 = mg.gap_decoder.decode_batch(X, return_weights=True)
    sT = int(gs.astype(int) @ mg.gap_T.astype(int) % 2)
    wg = (w0[0], w1[0]) if sT == 0 else (w1[0], w0[0])
    return np.array([min(wp[0] + wg[0], wp[1] + wg[1]), min(wp[0] + wg[1], wp[1] + wg[0])])
cnt = 0; rows = []
for i in range(nsh):
    if g_r[i] < 30: continue
    Wr0 = W_of(i, uX[i])
    best_c = int(np.argmin(Wr0)); oth = 1 - best_c
    # current R-all other weight
    Wcur_oth = Wr0[best_c] + g_r[i] * np.log(10) / 10
    imp = []
    for t in range(IM.K):
        J = uX[i] ^ np.eye(IM.K, dtype=np.uint8)[t]
        Wt = W_of(i, J)
        if Wt[oth] < Wcur_oth - 0.23:     # > 1 dB improvement
            imp.append((Wcur_oth - Wt[oth], t))
    if not imp: continue
    cnt += 1
    gain, t = max(imp)
    # distances from F_t to fired pass nodes and from G_t to fired growth nodes (min over parity)
    fp = np.flatnonzero(msyn[i][lg.regs])
    fg = np.flatnonzero(I[i, sel] * (np.isin(np.arange(len(sel)), Gn, invert=True)))
    dP = lg.Dp[Fn[t], fp].min() if len(fp) else INF
    dG = JG.Dp[Gn[t], fg].min() if len(fg) else INF
    rows.append((gain, t, dP, dG, JG.DB[Gn[t]].min(), lg.DB[Fn[t]].min()))
print('shots with gap_R>30 improved by single flips: %d' % cnt)
for r in sorted(rows, reverse=True)[:25]:
    print('  gain %.1f nats, t %d, dist to fired pass %.1f growth %.1f; boundary dist growth %.1f pass %.1f' % r)
import collections
print('t histogram', collections.Counter(r[1] for r in rows).most_common())
