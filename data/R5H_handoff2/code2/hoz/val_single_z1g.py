"""Exhaustive single-fault test of the Z sector under Z1G and Z2G (agent R4H), after val_single_joint.py (agent B).

Faults: every mechanism of stim's error model of the hand-off 'sim' circuit (with the gauge observables), every single
fault of the cat factory that passes verification injected at each repetition, and every mechanism of the pass's Z
decoding model (with its gauge label).  A fault passes if the rule rejects it (label check, gauge mismatch, x0 not
single-fault-like, heavier than W) or if the Z-type prediction (target matching + joint Z decoder) equals its effect.
The X sector is the jointX decoder of agent B, tested by R2K on the same circuit.
    python3 val_single_z1g.py <pir> <q> <tables_dir> <circ_dir> [safe_pairs.json] [W]"""
import os, sys, time, collections, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.environ.setdefault('JOINT_SECTORS', 'Z')
import numpy as np
import hsim, jointdec, gauge_rule


def safe_index(J, path):
    if not path or not os.path.exists(path):
        return set()
    d = json.load(open(path))
    kidx = {(tuple(int(x) for x in dd), int(o)): j for j, ((dd, o), p) in enumerate(J.hg['Z'].mech)}
    out = set()
    for (r1, o1), (r2, o2) in d['safe_keys']:
        a = kidx.get((tuple(r1), o1)); b = kidx.get((tuple(r2), o2))
        if a is not None and b is not None:
            out.add((min(a, b), max(a, b)))
    return out


def rules(J, X0, C0, pred, W, G, safe, Wcut=20.0):
    """Z1G: at most one final-touching mechanism in x0, final slice only; Z1P (Z1G+): at most one final-touching
    mechanism of any kind (all 378 are safe, full_safe.py); Z2G: Z1P or two single-slice final mechanisms forming a
    safe pair.  All need x0's gauge = G, x0's class = predicted class and min weight <= W."""
    gx0, nfin, single = gauge_rule.x0_features(J, X0)
    z1g = gauge_rule.z1g_mask(pred, C0, gx0, nfin, single, W, G, Wcut=Wcut, max_fin=1)
    z1p = gauge_rule.z1g_mask(pred, C0, gx0, nfin, np.ones(len(nfin), bool), W, G, Wcut=Wcut, max_fin=1)
    z2g = z1p.copy()
    for i, x in enumerate(X0):
        if z2g[i] or x is None or nfin[i] != 2 or not single[i]:
            continue
        x = np.asarray(x, dtype=np.int64)
        ff = sorted(int(j) for j in x[J.fin_touch[x]])
        if (ff[0], ff[1]) in safe and C0[i] == pred[i] and gx0[i] == G[i] and W[i].min() <= Wcut:
            z2g[i] = True
    return dict(Z1G=z1g, Z1P=z1p, Z2G=z2g), gx0, nfin, single


def main():
    a = sys.argv[1:]
    pir, q, tdir, circ = a[0], float(a[1]), a[2], a[3]
    spath = a[4] if len(a) > 4 else None
    Wcut = float(a[5]) if len(a) > 5 else 20.0
    t0 = time.time()
    H = hsim.Handoff(pir, circ, verbose=False)
    J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
    safe = safe_index(J, spath)
    print('setup %.0fs; safe pairs %d; gauge conflicts %s' % (time.time() - t0, len(safe), J.gauge_conflict), flush=True)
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
    rej_lab = (labs != D[:, H.i_cat]).any(axis=1)
    dpz = np.zeros((nH, len(H.HZ)), np.uint8); dpx = np.zeros((nH, len(H.HX)), np.uint8)
    dpz[:, H.c_src0] = D[:, H.i_src0]; dpx[:, H.c_srcf] = D[:, H.i_srcf]
    syn = J.syndromes([[] for _ in range(nH)], D, dpz, dpx, labs)['Z']
    G = gauge_rule.gauge_of_obs(O)
    t1 = time.time()
    W, Z, X0, C0, W0 = gauge_rule.decode_x0(J, syn, 'Z', skip_w=40.0)
    pred, pw = gauge_rule.summarize(W, Z)
    RU, gx0, nfin, single = rules(J, X0, C0, pred, W, G, safe, Wcut)
    z1g = RU['Z1G']
    print('hand-off faults decoded in %.0fs' % (time.time() - t1), flush=True)
    corr = (O[:, 1] ^ pZt ^ pred) == 0
    touch = syn.any(axis=1)
    kinds = collections.Counter(r[0] for r in rows)
    print('%s: %d hand-off fault classes (%s), r = %d' % (os.path.basename(pir), nH, dict(kinds), H.r))
    for name, acc in RU.items():
        acc = acc & ~rej_lab
        bad = np.flatnonzero(acc & ~corr)
        print('%s: accepted %d (with Z-sector events %d, gauge flips %d), rejected %d (label %d, rule %d), FAILED %d' % (
            name, acc.sum(), (acc & touch).sum(), (acc & (G != 0)).sum(), (~acc).sum(), rej_lab.sum(),
            (~acc & ~rej_lab).sum(), len(bad)), flush=True)
        for k in bad[:10]:
            print('   failing: %s dets %s obs %s; pZt %d pred %d c0 %d gx0 %d G %d nfin %d W %s' % (
                rows[k][0], [(int(x), str(cls[x])) for x in rows[k][1]][:8], rows[k][2], pZt[k], pred[k], C0[k],
                gx0[k], G[k], nfin[k], np.round(W[k], 1)))
    # rejected single faults that touch the Z sector: why (for the record)
    rz = touch & ~z1g & ~rej_lab
    print('Z-touching faults rejected by Z1G: %d (gauge mismatch %d, nfin>1 %d, two-slice %d, c0!=pred %d, heavy %d)' % (
        rz.sum(), (rz & (gx0 != G)).sum(), (rz & (nfin > 1)).sum(), (rz & (nfin == 1) & ~single).sum(),
        (rz & (C0 != pred)).sum(), (rz & (W.min(axis=1) > Wcut)).sum()), flush=True)
    # pass mechanisms alone, with their gauge labels
    d = J.A.dec['Z']
    hg = J.hg['Z']
    kidx = {(tuple(int(x) for x in dd), int(o)): j for j, ((dd, o), p) in enumerate(hg.mech)}
    M = len(d.mech)
    Sy = np.zeros((M, J.ndZ), dtype=np.uint8); Ob = np.zeros(M, np.uint8); Gp = np.zeros(M, np.int64)
    for k, ((dd, o), p) in enumerate(d.mech):
        Sy[k, list(dd)] = 1; Ob[k] = o
        Gp[k] = J.Lg[kidx[(tuple(int(x) for x in dd), int(o))]]
    pid = J.base['Z']['pir_ids']
    psrow = np.array([pid[i] >= 0 and 'PS' in J.A.tags[int(pid[i])] for i in range(len(pid))] +
                     [False] * (J.ndZ - len(pid)))
    rejp = Sy[:, psrow].any(axis=1)
    if d.lam_row is not None:
        rejp |= Sy[:, d.lam_row] == 1
    W, Z, X0, C0, W0 = gauge_rule.decode_x0(J, Sy, 'Z', skip_w=40.0)
    pred, pw = gauge_rule.summarize(W, Z)
    RU, gx0, nfin, single = rules(J, X0, C0, pred, W, Gp, safe, Wcut)
    for name, acc in RU.items():
        acc = acc & ~rejp
        nb = int((acc & (pred != Ob)).sum())
        print('pass mechanisms, sector Z, %s: %d, rejected by the pass %d, by the rule %d, FAILED %d' % (
            name, M, int(rejp.sum()), int((~acc & ~rejp).sum()), nb), flush=True)
    print('time %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
