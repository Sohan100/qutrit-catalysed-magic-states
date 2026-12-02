"""Exhaustive single-fault test of the K1 X rule together with the Z2G Z rule (agent R5H), after val_single_joint.py
(agent B) and val_single_z1g.py (agent R4H).

Faults: every mechanism of stim's error model of the hand-off 'sim' circuit, every single fault of the cat factory
that passes verification injected at each repetition, and every mechanism of the pass's own X and Z decoding models.
A hand-off fault passes if the rule rejects it or if the predictions (target matching + joint decoders) equal its
effect on both observables.  The X sector is accepted under K0 (residual zero) or K1 (residual weight <= 2 and the
lightest X solution x0 holds at most one residual-row mechanism, class(x0) = prediction), the Z sector under Z2G.
    python3 val_single_k1.py <pir> <q> <tables_dir> <circ_dir> <safe_pairs.json> [W]      (HANDOFF_R sets r)"""
import os, sys, time, collections, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.environ['JOINT_SECTORS'] = 'XZ'
import numpy as np
import hsim, jointdec, gauge_rule, krule
from val_single_z1g import safe_index, rules as zrules


def main():
    a = sys.argv[1:]
    pir, q, tdir, circ, spath = a[0], float(a[1]), a[2], a[3], a[4]
    Wcut = float(a[5]) if len(a) > 5 else 20.0
    t0 = time.time()
    H = hsim.Handoff(pir, circ, verbose=False)
    J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
    ctm = krule.cat_touch_mask(J)
    safe = safe_index(J, spath)
    print('setup %.0fs; r = %d; X model %s; Z model %s; cat-row mechanisms %d; safe pairs %d' % (
        time.time() - t0, H.r, J.notes['X']['ne'], J.notes['Z']['ne'], int(ctm.sum()), len(safe)), flush=True)
    cls = H.cls; ndet = len(cls)
    dem = H.sim_c.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    rows = []
    for inst in dem.flattened():
        if inst.type != 'error':
            continue
        ds = set(); ob = set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                ds ^= {t.val}
            elif t.is_logical_observable_id():
                ob ^= {t.val}
        rows.append(('handoff', tuple(sorted(ds)), tuple(sorted(ob))))
    pats = jointdec.cat_patterns(H)
    for j in range(H.r):
        for (flips, ph) in sorted(pats):
            d, o = jointdec.inject_response(H, j, xq=flips, zq=((0,) if ph else ()))
            rows.append(('cat', d, o))
    nH = len(rows)
    D = np.zeros((nH, ndet), dtype=np.uint8); O = np.zeros((nH, 7), dtype=np.uint8)
    for k, (_, d, o) in enumerate(rows):
        D[k, list(d)] = 1
        for x in o:
            O[k, x] = 1
    pXt, _, labs = H.dec.decode(D, 'Z'); pZt, _, _ = H.dec.decode(D, 'X')
    resb = (labs != D[:, H.i_cat]).astype(np.uint8)
    rw = resb.sum(axis=1)
    dpz = np.zeros((nH, len(H.HZ)), np.uint8); dpx = np.zeros((nH, len(H.HX)), np.uint8)
    dpz[:, H.c_src0] = D[:, H.i_src0]; dpx[:, H.c_srcf] = D[:, H.i_srcf]
    syn = J.syndromes([[] for _ in range(nH)], D, dpz, dpx, labs)
    G = gauge_rule.gauge_of_obs(O)
    t1 = time.time()
    selX = np.flatnonzero(rw <= 2)
    WX = np.full((nH, 2), np.inf); pXs = np.zeros(nH, np.uint8); pwX = np.full(nH, 0.5)
    c0X = np.full(nH, -1, np.int64); ncat = np.full(nH, -1, np.int64)
    W_, Z_, X0, C0, W0 = gauge_rule.decode_x0(J, syn['X'][selX], 'X', skip_w=40.0)
    pr, pw = gauge_rule.summarize(W_, Z_)
    nc, _ = krule.x0_cat_features(J, X0, ctm)
    WX[selX] = W_; pXs[selX] = pr; pwX[selX] = pw; c0X[selX] = C0; ncat[selX] = nc
    W_, Z_, X0z, C0z, W0z = gauge_rule.decode_x0(J, syn['Z'], 'Z', skip_w=40.0)
    pZs, pwZ = gauge_rule.summarize(W_, Z_)
    RU, gx0, nfin, single = zrules(J, X0z, C0z, pZs, W_, G, safe, Wcut)
    print('hand-off faults decoded in %.0fs' % (time.time() - t1), flush=True)
    corrX = (O[:, 0] ^ pXt ^ pXs) == 0
    corrZ = (O[:, 1] ^ pZt ^ pZs) == 0
    lightX = WX.min(axis=1) <= Wcut
    k0 = (rw == 0) & lightX
    k1 = krule.k1_mask(resb, ncat, c0X, pXs, WX, Wcut)
    kinds = collections.Counter(r[0] for r in rows)
    print('%s: %d hand-off fault classes (%s), r = %d; residual weight 0: %d, 1-2: %d, >2: %d' % (
        os.path.basename(pir), nH, dict(kinds), H.r, int((rw == 0).sum()), int(((rw > 0) & (rw <= 2)).sum()),
        int((rw > 2).sum())), flush=True)
    for xname, xacc in (('K0', k0), ('K1', k1)):
        for zname in ('Z2G',):
            acc = xacc & RU[zname]
            bad = np.flatnonzero(acc & ~(corrX & corrZ))
            print('%s + %s: accepted %d (nonzero residual %d), rejected %d, FAILED %d (X %d, Z %d)' % (
                xname, zname, int(acc.sum()), int((acc & (rw > 0)).sum()), int((~acc).sum()), len(bad),
                int((acc & ~corrX).sum()), int((acc & ~corrZ).sum())), flush=True)
            for k in bad[:12]:
                print('   failing: %s dets %s obs %s; res %s ncat %d pXt %d pXs %d c0 %d pw %.3g W %s | pZt %d pZs %d' % (
                    rows[k][0], [(int(x), str(cls[x])) for x in rows[k][1]][:10], rows[k][2], resb[k].tolist(),
                    ncat[k], pXt[k], pXs[k], c0X[k], pwX[k], np.round(WX[k], 1), pZt[k], pZs[k]))
    # X sector alone (the Z part of these faults decoded correctly or rejected above)
    for xname, xacc in (('K0', k0), ('K1', k1)):
        print('X sector alone %s: accepted %d, FAILED %d' % (xname, int(xacc.sum()), int((xacc & ~corrX).sum())))
    nz = (rw > 0) & (rw <= 2)
    print('nonzero residual <= 2: %d; K1 accepts %d (ncat 0: %d, 1: %d, 2+: %d, no x0 %d, c0 != pred %d, heavy %d)' % (
        int(nz.sum()), int((k1 & nz).sum()), int((nz & (ncat == 0)).sum()), int((nz & (ncat == 1)).sum()),
        int((nz & (ncat >= 2)).sum()), int((nz & (ncat < 0)).sum()), int((nz & (c0X != pXs) & (c0X >= 0)).sum()),
        int((nz & ~lightX).sum())), flush=True)
    ok = k1 & nz & corrX
    if ok.any():
        print('corrected single faults with a nonzero residual: max pwX %.3g, median %.3g' % (
            pwX[ok].max(), np.median(pwX[ok])))
    # pass mechanisms alone (no residual): X sector under K0/K1 and Z under Z2G
    for s in 'XZ':
        d = J.A.dec[s]
        nd = J.ndX if s == 'X' else J.ndZ
        M = len(d.mech)
        Sy = np.zeros((M, nd), dtype=np.uint8); Ob = np.zeros(M, np.uint8)
        for k, ((dd, o), p) in enumerate(d.mech):
            Sy[k, list(dd)] = 1; Ob[k] = o
        pid = J.base[s]['pir_ids']
        psrow = np.array([pid[i] >= 0 and 'PS' in J.A.tags[int(pid[i])] for i in range(len(pid))] +
                         [False] * (nd - len(pid)))
        rejp = Sy[:, psrow].any(axis=1)
        if d.lam_row is not None:
            rejp |= Sy[:, d.lam_row] == 1
        W_, Z_, X0p, C0p, W0p = gauge_rule.decode_x0(J, Sy, s, skip_w=40.0)
        pred, pw = gauge_rule.summarize(W_, Z_)
        if s == 'X':
            acc = ~rejp & (W_.min(axis=1) <= Wcut)
        else:
            hg = J.hg['Z']
            kidx = {(tuple(int(x) for x in dd), int(o)): j for j, ((dd, o), p) in enumerate(hg.mech)}
            Gp = np.array([J.Lg[kidx[(tuple(int(x) for x in dd), int(o))]] for (dd, o), p in d.mech])
            RUp, _, _, _ = zrules(J, X0p, C0p, pred, W_, Gp, safe, Wcut)
            acc = ~rejp & RUp['Z2G']
        nb = int((acc & (pred != Ob)).sum())
        print('pass mechanisms, sector %s: %d, rejected by the pass %d, by the rule %d, FAILED %d' % (
            s, M, int(rejp.sum()), int((~acc & ~rejp).sum()), nb), flush=True)
    print('time %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
