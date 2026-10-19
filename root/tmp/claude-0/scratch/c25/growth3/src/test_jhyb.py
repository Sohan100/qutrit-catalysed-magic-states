import os, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C, passdec, sample, g3run, xsplit, jhyb
from post.mirror import decode_gap
from post.soft import pir_det_tags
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
tags = pir_det_tags(P.pir)
for sec in sys.argv[6].split(','):
    IM = P.IM[sec]; m = A.m[sec]
    msyn = m.syndromes(D)
    if m.flag_cols: msyn[:, m.flag_cols] = 0
    gsyn = I[:, IM.sel].copy(); iv = gsyn[:, IM.g_cols].copy(); msyn[:, IM.final_cols] = iv; gsyn[:, IM.g_cols] = 0
    mg, sel = P.GD[sec]
    circ, _ = G.standalone_circuit(sec)
    wit = [j for j, src in enumerate(m.det_src) if src[0] == 'pir' and ('WIT' in tags[src[1]] or 'CPF' in tags[src[1]])] if sec == 'X' else None
    t0 = time.process_time()
    H = jhyb.JHyb(m, circ, list(zip(IM.final_cols.tolist(), IM.g_cols.tolist())), mg, drop_dets=m.flag_cols, constraint_dets=wit)
    print('%s: JHyb build %.1fs cpu, %s' % (sec, time.process_time() - t0, H.J.notes), flush=True)
    t0 = time.process_time()
    ph, gh, inf = H.decode(msyn, gsyn)
    print('%s: JHyb decode %d shots %.1fs cpu, stats %s' % (sec, len(idx), time.process_time() - t0, H.stats), flush=True)
    if sec == 'Z':
        sz = P.JZ.syndromes('Z', D, I)
        pj, gj = decode_gap(P.JZ.m['Z'], sz)
        d = gh - gj
        print('Z: JHyb vs joint matching: pred differ %d; gap diff >0.1 dB: %d (JHyb lower %d, higher %d); >5 dB: lower %d higher %d; max |d| %.2f' % (
            (ph != pj).sum(), (np.abs(d) > 0.1).sum(), (d < -0.1).sum(), (d > 0.1).sum(), (d < -5).sum(), (d > 5).sum(), np.abs(d).max()))
        big = np.flatnonzero(np.abs(d) > 5)[:8]
        for i in big: print('   shot %d jhyb %.1f matching %.1f' % (i, gh[i], gj[i]))
    else:
        uX = IM.infer(msyn, gsyn)
        for lab, mode, rset in (('R-all', 'all', 'defects'), ('single-all', 'single', 'all')):
            XS = xsplit.XSplit(A, IM, mg, sel, oi, mode=mode, rset=rset)
            t0 = time.process_time()
            px, gx, _ = XS.decode(D, I, uX)
            d = gh - gx
            print('X: JHyb vs XSplit %s (%.1fs): pred differ %d; JHyb lower by >1 dB %d, higher by >1 dB %d (>5 dB: lower %d higher %d)' % (
                lab, time.process_time() - t0, (ph != px).sum(), (d < -1).sum(), (d > 1).sum(), (d < -5).sum(), (d > 5).sum()))
