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
res = {}
for mode, rset in (('all', 'defects'), ('single', 'defects'), ('single', 'all')):
    XS = xsplit.XSplit(A, IM, mg, sel, oi, mode=mode, rset=rset)
    XS.decode(D[:100], I[:100], uX[:100])
    c0 = time.process_time()
    pr, gp, info = XS.decode(D, I, uX)
    res[(mode, rset)] = (pr, gp)
    print('%s/%s: cpu %.1fs, variants %d evaluated %d' % (mode, rset, time.process_time() - c0, XS.stats['variants'], XS.stats['evaluated']), flush=True)
a = res[('all', 'defects')]; b = res[('single', 'defects')]; c = res[('single', 'all')]
print('single/defects vs all/defects: pred differ %d, |gap diff|>0.01 dB %d' % ((a[0] != b[0]).sum(), (np.abs(a[1] - b[1]) > 0.01).sum()))
print('single/all vs single/defects: pred differ %d, gap lower by >0.01 dB %d, by >5 dB %d (gap>30: %d)' % ((c[0] != b[0]).sum(), (c[1] < b[1] - 0.01).sum(), (c[1] < b[1] - 5).sum(), ((c[1] < b[1] - 5) & (b[1] > 30)).sum()))
# examine big drops: which check flip gives the drop and what is around it
XSa = xsplit.XSplit(A, IM, mg, sel, oi, mode='single', rset='all')
big = np.flatnonzero((c[1] < b[1] - 5) & (b[1] > 30))[:15]
# growth: round-1 detector of each S check's big-code check
from collections import defaultdict
r1 = {}
for j, d in enumerate(G.dets):
    if d['sector'] == 'X' and d['round'] == 1:
        r1[d['check']] = j
gchk = {}
for j in IM.sel:
    d = G.dets[j]
    if d['ref'] is not None: gchk[d['ref'][1]] = d['check']
# pass: last diff detector of each Z check before FINAL
lastdet = {}
for t in IM.checks:
    ch = oi.chains['Z|%d' % t]
    ds = [e[0] for e in ch if e[1] != 'FINAL' and e[0] >= 0]
    lastdet[t] = ds[-1]
import itertools
adj = {t: set() for t in IM.checks}
HZ = oi.HZ
for t1 in IM.checks:
    for t2 in IM.checks:
        if t1 != t2 and (HZ[t1] & HZ[t2]).any(): adj[t1].add(t2)
for i in big:
    # find the single flip giving the lowest other-class
    J0 = uX[i]
    best = None
    S1 = sel
    R = np.flatnonzero(iv[i] | uX[i])
    rows = [J0.copy()] + [J0 ^ np.eye(IM.K, dtype=np.uint8)[t] for t in range(IM.K)]
    out = []
    for t, J in enumerate(rows):
        Dv = D[i:i+1]; Iv = I[i:i+1]
        pr1, gp1, inf1 = XSa.decode(Dv, Iv, J[None, :])
        out.append(inf1['gapu'][0])
    out = np.array(out)
    tbest = int(np.argmin(out[1:]))
    print('shot %d gap_R %.1f gap_all %.1f | best flip t=%d (gap %.1f) | R=%s adjR=%s | I_t %d u_t %d | pass last det fired %d | growth r1 fired %d | fired growth X %d' % (
        i, b[1][i], c[1][i], tbest, out[1 + tbest], R.tolist(), sorted(set().union(*[adj[x] for x in R])) if len(R) else [], iv[i, tbest], uX[i, tbest],
        D[i, lastdet[tbest]], I[i, r1[gchk[tbest]]], I[i, sel].sum()))
