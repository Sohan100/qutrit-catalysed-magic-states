"""Exhaustive single-fault test of the joint rule (agent B_handoff2), after src/val_single.py of the hand-off.

Faults: every mechanism of stim's error model of the hand-off 'sim' circuit, every single fault of the cat factory
that passes verification injected at each repetition, and every mechanism of the pass's own decoding model (both
sectors).  A hand-off fault passes if the joint rule rejects it (cat parities differ from the target decoder's crossing
labels, or a sector's lightest explanation is heavier than W) or if the combined prediction (target matching + joint
source decoder with an otherwise fault-free pass record) equals its effect on both observables.  A pass fault passes
if the joint decoder returns its observable.
    python3 val_single_joint.py <pir> <q> [W]
"""
import os, sys, time, collections
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import stim
import hsim, jointdec


def main():
    a = sys.argv[1:]
    pir = a[0]; q = float(a[1]); Wcut = float(a[2]) if len(a) > 2 and not a[2].startswith('--') else 20.0
    base = os.environ.get('B_BASE', os.path.dirname(HERE))
    tdir = a[a.index('--tables') + 1] if '--tables' in a else os.path.join(base, 'tables')
    t0 = time.time()
    H = hsim.Handoff(pir, os.path.join(base, 'circ'), verbose=False)
    J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
    print('setup %.0fs; joint model %s; hand-off %s' % (time.time() - t0, J.notes, dict(J.cnt)), flush=True)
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
    D = np.zeros((nH, ndet), dtype=np.uint8); O = np.zeros((nH, 2), dtype=np.uint8)
    for k, (_, d, o) in enumerate(rows):
        D[k, list(d)] = 1
        for x in o:
            O[k, x] = 1
    pXt, _, labs = H.dec.decode(D, 'Z'); pZt, _, _ = H.dec.decode(D, 'X')
    catobs = D[:, H.i_cat]
    rej_lab = (labs != catobs).any(axis=1)
    dpz = np.zeros((nH, len(H.HZ)), np.uint8); dpx = np.zeros((nH, len(H.HX)), np.uint8)
    dpz[:, H.c_src0] = D[:, H.i_src0]; dpx[:, H.c_srcf] = D[:, H.i_srcf]
    syn = J.syndromes([[] for _ in range(nH)], D, dpz, dpx, labs)
    t1 = time.time()
    res = {}
    for s in 'XZ':
        pred, pw, W, Z = J.decode(syn[s], s, skip_w=40.0)
        res[s] = (pred, pw, W)
    print('hand-off faults decoded in %.0fs' % (time.time() - t1), flush=True)
    pXs, pwX, WX = res['X']; pZs, pwZ, WZ = res['Z']
    heavy = (WX.min(axis=1) > Wcut) | (WZ.min(axis=1) > Wcut)
    rej = rej_lab | heavy
    corr = ((O[:, 0] ^ pXt ^ pXs) == 0) & ((O[:, 1] ^ pZt ^ pZs) == 0)
    touch = syn['X'].any(axis=1) | syn['Z'].any(axis=1)
    bad = np.flatnonzero(~rej & ~corr)
    kinds = collections.Counter(rows[k][0] for k in range(nH))
    print('%s: %d hand-off fault classes (%s), r = %d' % (os.path.basename(pir), nH, dict(kinds), H.r))
    print('joint rule: rejected %d (label check %d, heavy %d), corrected %d (with source events %d), FAILED %d' % (
        rej.sum(), rej_lab.sum(), (heavy & ~rej_lab).sum(), (~rej & corr).sum(), (~rej & corr & touch).sum(),
        len(bad)), flush=True)
    for k in bad[:12]:
        print('   failing fault: %s dets %s obs %s; pX t/s %d/%d pZ t/s %d/%d pw %.3g %.3g W %s %s' % (
            rows[k][0], [(int(x), str(cls[x])) for x in rows[k][1]][:10], rows[k][2], pXt[k], pXs[k], pZt[k], pZs[k],
            pwX[k], pwZ[k], np.round(WX[k], 2), np.round(WZ[k], 2)))
    # the smallest posterior and gap of the corrected single faults with source events (for the record)
    ok = ~rej & corr & touch
    if ok.any():
        print('corrected faults with source events: max pwX %.3g, max pwZ %.3g' % (pwX[ok].max(), pwZ[ok].max()))
    # pass mechanisms alone
    for s in 'XZ':
        d = J.A.dec[s]
        nd = J.ndX if s == 'X' else J.ndZ
        M = len(d.mech)
        Sy = np.zeros((M, nd), dtype=np.uint8); Ob = np.zeros(M, np.uint8)
        for k, ((dd, o), p) in enumerate(d.mech):
            Sy[k, list(dd)] = 1; Ob[k] = o
        # a pass fault that flips lambda or a post-selected detector is rejected by the pass (tl2s rule, engine)
        pid = J.base[s]['pir_ids']
        psrow = np.array([pid[i] >= 0 and 'PS' in J.A.tags[int(pid[i])] for i in range(len(pid))] +
                         [False] * (nd - len(pid)))
        rejp = Sy[:, psrow].any(axis=1)
        if d.lam_row is not None:
            rejp |= Sy[:, d.lam_row] == 1
        pred, pw, W, Z = J.decode(Sy, s, skip_w=40.0)
        hv = (W.min(axis=1) > Wcut) | rejp
        nb = int(((pred != Ob) & ~hv).sum())
        print('pass mechanisms, sector %s: %d, rejected (lambda, PS) %d, heavy %d, FAILED %d' % (
            s, M, int(rejp.sum()), int((hv & ~rejp).sum()), nb), flush=True)
        for k in np.flatnonzero((pred != Ob) & ~hv)[:5]:
            print('   failing pass mechanism %s obs %d pw %.3g W %s' % (d.mech[k][0][0], Ob[k], pw[k], W[k]))
    print('time %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
