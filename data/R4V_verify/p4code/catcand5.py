# Paired candidate decoder for TL2 catalysts (agent R3P_posterior), v5 of the driver: arm C' (C's posterior v3, lambda
# prior QREC for every recovered shot, total-estimate cap) and arm P4 (posterior v4: residual hypotheses, span-fatal
# test, silent transients in the estimate and, for shots whose estimate is below SIL_GATE, in the Z decoding; lambda
# prior Q0 for recovered shots with a zero final syndrome and Q1 for the others) on the same chunk.
#   python3 catcand5.py pir shots(.jsonl[.gz]) n_total lam_q out.npz [qrec=2e-2] [cap=1e-2] [limit] [offset]
# env: FIT_SHOTS, Q0 (default 2e-3), Q1 (default 1e-2), SIL_GATE (1e-4), SIL_MIN (1e-6), SIL_TOPB (4), ACC_RESID,
# SIL_SCALE.
import sys, os, time, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PROTO = os.environ.get('PROTOSIM', '@QCAT_ROOT@/root/home/claude/work/protosim')
if not os.path.isdir(PROTO):
    PROTO = '@QCAT_ROOT@/root/home/claude/work/protosim'
sys.path.insert(0, PROTO)
sys.path.insert(0, HERE)
from post.soft import SoftAnalyzer
from post.liftgap import LiftGap2
from post.liftgap_t import decode_with_extras, rows_for
from post.decoders import fidelity
from shots import load_rows
from catpost4 import CatPosterior4


def silent_sigs(CP):
    """{(nodes, tl): odds} of the dephasing outcome of the silent transients (Z on the controls of the crossed CC ops)"""
    tr = CP.tr
    from collections import defaultdict
    acc = defaultdict(float)
    cc_by_t = defaultdict(list)
    for idx, tk, r, q, t in tr.cc:
        cc_by_t[t].append((tk, idx))
    for t1 in range(len(tr.data)):
        E1 = tr.ev.get(t1)
        if E1 is None:
            continue
        cct = np.array([tk for tk, _ in sorted(cc_by_t[t1])], dtype=float)
        cci = [i for _, i in sorted(cc_by_t[t1])]
        for cls, types, col in (('XO', ('Z',), 1), ('ZO', ('X',), 2), ('MX', ('Z', 'X'), 3)):
            it = sorted(set(i['inter'][t1] for i in tr.inst if t1 in i['inter'] and i['key'][0] in types))
            if not it:
                continue
            nf = 2 if cls != 'MX' else 4
            opts = [E1]
            if cls == 'XO':
                opts += [tr.ev.get(t2) for t2 in tr.partner['X'].get(t1, [])]
            elif cls == 'ZO':
                opts += [tr.ev.get(t2) for t2 in tr.partner['Z'].get(t1, [])]
            bounds = [-1e9] + it + [1e9]
            for lo, hi in zip(bounds[:-1], bounds[1:]):
                m1 = (E1[:, 0] > lo) & (E1[:, 0] < hi)
                if not m1.any():
                    continue
                for E2 in opts:
                    if E2 is None:
                        continue
                    a2 = E2[(E2[:, 0] > lo) & (E2[:, 0] < hi)]
                    if not len(a2):
                        continue
                    for e1 in E1[m1]:
                        p1 = nf * e1[col]
                        if p1 <= 0:
                            continue
                        for e2 in a2[a2[:, 0] > e1[0]]:
                            sel = np.flatnonzero((cct > e1[0]) & (cct < e2[0]))
                            if not len(sel):
                                continue
                            nodes = frozenset(); tl = 0
                            for j in sel:
                                nd, tt = CP.cc_sig[cci[j]]
                                nodes = nodes ^ nd; tl ^= tt
                            if not nodes and tl == 0:
                                continue
                            acc[(nodes, tl)] += p1 * 2 * e2[col] * 0.5 * 0.5 * CP.sil_scale   # silent, then Z w.p. 1/2
    return dict(acc)


def xdecode(An, D, sel):
    m = An.m['X']
    synd = m.syndromes(D[sel])
    if m.flag_cols:
        synd[:, m.flag_cols] = 0
    pp, gg = m.ilp.decode(synd)
    _, pw = m.ilp.soft_decode(m.syndromes(D[sel]))
    return pp, gg, pw


def main():
    pir, shots_file, n_total, LAMQ, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    QREC = float(sys.argv[6]) if len(sys.argv) > 6 else 2e-2
    CAP = float(sys.argv[7]) if len(sys.argv) > 7 else 1e-2
    limit = int(sys.argv[8]) if len(sys.argv) > 8 else 0
    offset = int(sys.argv[9]) if len(sys.argv) > 9 else 0
    sil_ex = bool(int(os.environ.get('SIL_EXTRAS', '1')))
    acc_resid = int(os.environ.get('ACC_RESID', '0'))
    only4 = os.environ.get('ARMS', 'both') == 'P4'
    t0 = time.time()
    A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
    mZ = A.m['Z']
    lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
    A2 = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=QREC, rej_mode='mark') if QREC != LAMQ else A
    Q0 = float(os.environ.get('Q0', 2e-3)); Q1 = float(os.environ.get('Q1', 1e-2))
    A0 = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=Q0, rej_mode='mark')
    A1 = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=Q1, rej_mode='mark')
    SIL_GATE = float(os.environ.get('SIL_GATE', 1e-4)); SIL_MIN = float(os.environ.get('SIL_MIN', 1e-6))
    SIL_TOPB = int(os.environ.get('SIL_TOPB', 4))
    CP = CatPosterior4(pir, lgZ, mZ, LAMQ, catfinal=A.catfinal, kappa_m=0.5, max_missing=2, max_resid=0,
                       sil_scale=float(os.environ.get('SIL_SCALE', 1.0)))
    SIL = silent_sigs(CP) if sil_ex else {}
    sil_list = [(np.array(sorted(n), dtype=np.int64), tl, x) for (n, tl), x in SIL.items() if x >= SIL_MIN]
    print('init %.0fs; persistent table %d patterns; silent R_tot %.3g, %d silent signatures (odds sum %.3g)' % (
        time.time() - t0, len(CP.T), CP.R_tot, len(SIL), sum(SIL.values())), flush=True)
    r = load_rows(shots_file, A.ndet, len(A.outer['data_ids']))
    D = r['D']
    S = D.shape[0]
    hi = (offset + limit) if limit else S
    sl = np.zeros(S, dtype=bool); sl[offset:hi] = True
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    psok = ~D[:, ps].any(axis=1)
    lam_raw, syn0 = A.catfinal.decode(r['fin'], correct=False)
    tl2 = A.cser.accept_matrix2(D)
    ok = psok & tl2 & syn0 & (lam_raw == 1)
    fit_path = os.environ.get('FIT_SHOTS')
    if fit_path:
        rf = load_rows(fit_path, A.ndet, len(A.outer['data_ids']))
        Df = rf['D']
        lrf, s0f = A.catfinal.decode(rf['fin'], correct=False)
        okf = (~Df[:, ps].any(axis=1)) & A.cser.accept_matrix2(Df) & s0f & (lrf == 1)
        CP.fit(Df[okf])
        del rf, Df
    else:
        CP.fit(D[ok])
    early = np.zeros(S, dtype=bool)
    g2 = max(CP.g2_first.values())
    for key, ds in A.cser.series.items():
        M = D[:, ds]
        cnt = M.sum(axis=1)
        fdev = np.argmax(M, axis=1)
        L = len(ds)
        contig = (cnt == (L - fdev)) & (cnt >= 2)
        tk = np.array(CP.slot_ticks[key])
        prev = np.where(fdev > 0, tk[np.maximum(fdev - 1, 0)], -1)
        early |= contig & (prev < g2)
    cand = np.flatnonzero(psok & ~(tl2 & syn0) & sl & ~early & ~(syn0 & (lam_raw != 1)))
    t1 = time.time()
    inf3, inf4 = {}, {}
    lam_stat = []
    for i in cand:
        a = CP.explain2(D[i], r['fin'][i], bool(syn0[i]), int(lam_raw[i]))
        if a is not None and a['lam'] == 1 and a['est_cat'] < CAP:
            inf3[int(i)] = a
        b = CP.explain4(D[i], r['fin'][i], bool(syn0[i]), int(lam_raw[i]), acc_resid=acc_resid)
        if b is not None and b.get('lam', -1) >= 0 and b.get('acc'):
            lam_stat.append((int(syn0[i]), int(b['lam']), float(b['est_cat'])))
        if b is not None and b.get('lam') == 1 and b['acc'] and b['est_cat'] < CAP:
            inf4[int(i)] = b
    rec = np.array(sorted(set(inf3) | set(inf4)), dtype=np.int64)
    print('rows %d (slice %d-%d), production ok %d, candidates %d, recovered v3 %d, v4 %d, union %d (%.0fs)' % (
        S, offset, hi, ok.sum(), len(cand), len(inf3), len(inf4), len(rec), time.time() - t1), flush=True)
    res = dict(n_rows=S, n_ok=int(ok.sum()), n_total=n_total, idx_ok=np.flatnonzero(ok), s=r['s'], offset=offset, hi=hi,
               n_cand=len(cand), lam_stat=np.array(lam_stat, dtype=float).reshape(-1, 3))
    if len(rec):
        sh = dict(D=D, fx=r['fx'], fz=r['fz'], psi=r['psi'], ok=ok)
        mask = np.zeros(S, dtype=bool); mask[rec] = True
        t2 = time.time()
        Dr = D[rec]
        if only4:
            pX3 = np.zeros(len(rec), np.uint8); gX3 = np.zeros(len(rec)); pwX3 = np.ones(len(rec))
        else:
            pX3, gX3, pwX3 = xdecode(A2, D, rec)
        s0r = syn0[rec]
        pX4 = np.zeros(len(rec), np.uint8); gX4 = np.zeros(len(rec)); pwX4 = np.zeros(len(rec))
        for An, msk in ((A0, s0r), (A1, ~s0r)):
            if msk.any():
                a_, b_, c_ = xdecode(An, D, rec[msk])
                pX4[msk] = a_; gX4[msk] = b_; pwX4[msk] = c_
        sZ = mZ.syndromes(Dr)
        Xz = rows_for(lgZ, sZ)
        fzx = (r['fx'][rec][:, A.zbar_pos].sum(axis=1) % 2)
        a3 = fzx ^ pX3; a4 = fzx ^ pX4
        fzb = (r['fz'][rec][:, A.xbar_pos].sum(axis=1) % 2)
        in3 = np.array([int(i) in inf3 for i in rec]); in4 = np.array([int(i) in inf4 for i in rec])
        ex3 = [inf3[int(i)]['extras'] if int(i) in inf3 else [] for i in rec]
        if only4:
            pZ3 = np.zeros(len(rec), np.uint8); gZ3 = np.zeros(len(rec)); pwZ3 = np.ones(len(rec))
        else:
            pZ3, gZ3, pwZ3 = decode_with_extras(lgZ, Xz, ex3)
        t3 = time.time()
        exb = [inf4[int(i)]['extras'] if int(i) in inf4 else [] for i in rec]
        pZ4, gZ4, pwZ4 = decode_with_extras(lgZ, Xz, exb)
        e4b = 0.75 * pwX4 + pwZ4 + np.array([inf4[int(i)]['est_cat'] if int(i) in inf4 else 1.0 for i in rec])
        gate = np.flatnonzero(in4 & (e4b <= SIL_GATE)) if sil_list else np.zeros(0, np.int64)
        nex = []
        ex4 = []
        for kk in gate:
            base = inf4[int(rec[kk])]['extras']
            d = {}
            for (nd, tl, w, x) in base:
                d[(nd.tobytes(), tl)] = [nd, tl, x]
            topb = sorted(base, key=lambda e: -e[3])[:SIL_TOPB]
            for (sn, stl, sx) in sil_list:
                k = (sn.tobytes(), stl)
                if k in d:
                    d[k][2] += sx
                else:
                    d[k] = [sn, stl, sx]
                for (nd, tl, w, x) in topb:
                    cn = np.setxor1d(nd, sn).astype(np.int64)
                    k2 = (cn.tobytes(), tl ^ stl)
                    if k2 in d:
                        d[k2][2] += x * sx
                    else:
                        d[k2] = [cn, tl ^ stl, x * sx]
            exl = [(v[0], v[1], -math.log(max(v[2], 1e-300)), v[2]) for v in d.values() if (len(v[0]) or v[1])]
            ex4.append(exl); nex.append(len(exl))
        sil_dec = np.zeros(len(rec), bool)
        # base decision kept (pZ4, gZ4); the silent-transient model only raises the estimate: pwZ4 = max(base, silent)
        pZ4s = pZ4.copy(); gZ4s = gZ4.copy(); pwZ4s = pwZ4.copy(); pwZ4b = pwZ4.copy()
        if len(gate):
            pg, gg, pwg = decode_with_extras(lgZ, Xz[gate], ex4)
            pZ4s[gate] = pg; gZ4s[gate] = gg; pwZ4s[gate] = pwg; sil_dec[gate] = True
            pwZ4[gate] = np.where(pg == pZ4[gate], np.maximum(pwZ4[gate], pwg), np.maximum(np.maximum(pwZ4[gate], pwg), 0.5))
        pwX = pwX3
        F3 = fidelity(r['psi'][rec], a3, fzb ^ pZ3)
        F4 = fidelity(r['psi'][rec], a4, fzb ^ pZ4)
        F4s = fidelity(r['psi'][rec], a4, fzb ^ pZ4s)
        g = lambda dd, k, dflt: np.array([dd[int(i)][k] if int(i) in dd else dflt for i in rec])
        print('decoded %d recovered shots (X+v3 %.0fs, v4 Z %.0fs, %d with silent extras, mean %.0f)' % (len(rec), t3 - t2, time.time() - t3, len(gate), np.mean(nex) if nex else 0), flush=True)
        res.update(idx_rec=rec, in3=in3, in4=in4, pwX=pwX3, gX=gX3, pwX4=pwX4, gX4=gX4, syn0=syn0[rec], sil_dec=sil_dec,
                   pwZ3=pwZ3, gZ3=gZ3, F3=F3, est_cat3=g(inf3, 'est_cat', 1.0), p_fatal3=g(inf3, 'p_fatal', 1.0),
                   pwZ4=pwZ4, gZ4=gZ4, F4=F4, pwZ4b=pwZ4b, pwZ4s=pwZ4s, gZ4s=gZ4s, F4s=F4s, est_cat4=g(inf4, 'est_cat', 1.0), p_span=g(inf4, 'p_span', 1.0),
                   p_shift=g(inf4, 'p_shift', 1.0), p_sil=g(inf4, 'p_sil', 1.0), p_lw4=g(inf4, 'p_lw', 1.0),
                   p_xl4=g(inf4, 'p_xl', 1.0), map_tau=g(inf4, 'map_tau', -1.0), map_t=g(inf4, 'map_t', -1),
                   map_nre=g(inf4, 'map_nre', -1), map_nmi=g(inf4, 'map_nmi', -1))
        e3 = 0.75 * pwX + pwZ3 + res['est_cat3']
        e4 = 0.75 * pwX4 + pwZ4 + res['est_cat4']
        for nm, e, F, m in (('C\'', e3, F3, in3 & (e3 < 1e-2)), ('P4', e4, F4, in4 & (e4 < 1e-2))):
            bad = (F < 1 - 1e-6) & m
            print('%-3s kept %d failures %d |' % (nm, m.sum(), bad.sum()), ' '.join('<=%.0e: %d/%d/%.2g' % (t, (bad & (e <= t)).sum(), (m & (e <= t)).sum(), e[m & (e <= t)].sum()) for t in (1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2)), flush=True)
    np.savez(out, **res)
    print('total %.0fs' % (time.time() - t0))


main()
