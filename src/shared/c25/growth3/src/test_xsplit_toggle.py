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
circ, _ = G.standalone_circuit('X')
res = {}
for lab, mode, rset, tog in (('R-all', 'all', 'defects', False), ('R-all+toggle', 'all', 'defects', True), ('single-all', 'single', 'all', False), ('single-all+R-all-like', 'single', 'all', True)):
    XS = xsplit.XSplit(A, IM, mg, sel, oi, mode=mode, rset=rset)
    if tog:
        cost = XS.setup_toggles(circ)
        if lab == 'R-all+toggle':
            print('toggle costs (dB) per check, label change:', np.round(cost[:, 1] * 10 / np.log(10), 1).tolist())
            print('toggle min no-change %.1f dB, change %.1f dB' % tuple(cost.min(axis=0) * 10 / np.log(10)))
    XS.decode(D[:100], I[:100], uX[:100])
    c0 = time.process_time()
    pr, gp, info = XS.decode(D, I, uX)
    res[lab] = (pr, gp)
    print('%s: cpu %.1fs' % (lab, time.process_time() - c0), flush=True)
a, b, c = res['R-all'], res['R-all+toggle'], res['single-all']
print('R-all+toggle vs single-all: pred differ %d; gap lower than single-all by >1 dB: %d, higher by >5 dB %d (gap>30: %d)' % (
    (b[0] != c[0]).sum(), (b[1] < c[1] - 1).sum(), (b[1] > c[1] + 5).sum(), ((b[1] > c[1] + 5) & (c[1] > 30)).sum()))
print('R-all vs single-all: higher by >5 dB %d' % (a[1] > c[1] + 5).sum())
d = res['single-all+R-all-like']
print('single-all+toggle vs single-all: lower by >1dB %d' % (d[1] < c[1] - 1).sum())
