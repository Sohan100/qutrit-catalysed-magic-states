"""Pair tests of the X sector under K0 and K1 (agent R5H), after val_pairs_joint.py (agent B).

Part A, extended X model.  Pairs of distinct mechanisms of the joint X model (pass and hand-off mechanisms with the same
rows and observable are one mechanism).  A pair is rejected if it flips a post-selected pass detector or lambda, if its
residual rows have weight > 2, or by the rule (K0: residual zero; K1: x0 with at most one residual-row mechanism and
class(x0) = prediction; both: min weight <= W).  Otherwise it must decode to its observable.  Pairs: every pair of late
mechanisms (touching the last noisy pass round, the final rows or a hand-off row) whose row sets intersect or are
joined by one mechanism, with a member in the hand-off rows; plus a random sample of the other late pairs.

Part B, target crossings.  Pairs (t, m) of hand-off faults at the level of the circuit: t a fault with target Z-check
detectors and a cat parity (a column crossing, decoded by the target matching with its labels), m any hand-off fault
that touches a cat parity or a source round, or a second crossing.  Full pipeline: target matching, residual, joint X
decoder, rule.  This covers a target X fault next to a CZ, whose two labelings differ by a kappa pattern.

Syndromes are decoded once (memo), pairs share the result.
    python3 val_pairs_k1.py <pir> <q> <tables_dir> <circ_dir> [W] [--far N] [--partB-max N]    (HANDOFF_R sets r)"""
import os, sys, time, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.environ.setdefault('JOINT_SECTORS', 'X')
import numpy as np
import hsim, jointdec, gauge_rule, krule


def decode_rule(J, ctm, syn, Wcut, B=4000, tag=''):
    """decode unique syndromes; returns per-row pred, K0 and K1 acceptance"""
    keys = [s.tobytes() for s in syn]
    uniq = {}
    for i, k in enumerate(keys):
        uniq.setdefault(k, i)
    ui = np.array(sorted(uniq.values()), dtype=np.int64)
    t0 = time.time()
    pred = np.zeros(len(ui), np.uint8); W = np.full((len(ui), 2), np.inf); c0 = np.full(len(ui), -1, np.int64)
    nc = np.full(len(ui), -1, np.int64)
    for b0 in range(0, len(ui), B):
        ii = ui[b0:b0 + B]
        W_, Z_, X0, C0, W0 = gauge_rule.decode_x0(J, syn[ii], 'X', skip_w=40.0)
        pr, pw = gauge_rule.summarize(W_, Z_)
        n_, _ = krule.x0_cat_features(J, X0, ctm)
        pred[b0:b0 + len(ii)] = pr; W[b0:b0 + len(ii)] = W_; c0[b0:b0 + len(ii)] = C0; nc[b0:b0 + len(ii)] = n_
        print('   %s decoded %d / %d unique syndromes, %.0fs' % (tag, b0 + len(ii), len(ui), time.time() - t0), flush=True)
    pos = {int(i): k for k, i in enumerate(ui)}
    m = np.array([pos[uniq[k]] for k in keys], dtype=np.int64)
    return pred[m], W[m], c0[m], nc[m], len(ui)


def main():
    a = sys.argv[1:]
    pir, q, tdir, circ = a[0], float(a[1]), a[2], a[3]
    Wcut = float(a[4]) if len(a) > 4 and not a[4].startswith('--') else 20.0
    nfar = int(a[a.index('--far') + 1]) if '--far' in a else 5000
    bmax = int(a[a.index('--partB-max') + 1]) if '--partB-max' in a else 400000
    t0 = time.time()
    H = hsim.Handoff(pir, circ, verbose=False)
    J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
    ctm = krule.cat_touch_mask(J)
    rng = np.random.default_rng(7)
    hg = J.hg['X']; nd = hg.nd; M = hg.ne
    dr = np.array(J.dround['X'])
    pid = J.base['X']['pir_ids']
    bad_row = np.zeros(nd, bool)
    for i in range(len(pid)):
        if pid[i] >= 0 and 'PS' in J.A.tags[int(pid[i])]:
            bad_row[i] = True
    if hg.lam_row is not None:
        bad_row[hg.lam_row] = True
    cat_row = np.zeros(nd, bool); cat_row[J.cat_rows] = True
    ho_row = np.zeros(nd, bool); ho_row[J.cat_rows] = True; ho_row[J.src_rows.ravel()] = True
    ho_row[J.base['X']['finrows']] = True
    Rfin = int(dr[J.base['X']['finrows'][0]])
    late_round = Rfin - 2
    rows = [np.array(dd, dtype=np.int64) for (dd, o), p in hg.mech]
    obs = np.array([o for (dd, o), p in hg.mech], dtype=np.uint8)
    late = np.array([len(r) > 0 and dr[r].max() >= late_round and not bad_row[r].any() for r in rows])
    L = np.flatnonzero(late)
    by_row = collections.defaultdict(list)
    for j in L:
        for x in rows[j]:
            by_row[int(x)].append(j)
    near = set()
    for j in L:
        ext = set(int(x) for x in rows[j])
        for x in list(ext):
            for k in by_row[x]:
                ext.update(int(y) for y in rows[k])
        cand = set()
        for x in ext:
            cand.update(by_row[x])
        for k in cand:
            if k > j:
                near.add((j, k))
    touch_ho = np.array([len(r) > 0 and ho_row[r].any() for r in rows])
    near_ho = sorted(pp for pp in near if touch_ho[pp[0]] or touch_ho[pp[1]])
    # every near pair with a residual-row member (the pairs K1 can accept with a nonzero residual), and a sample of
    # the other near pairs with a member in the hand-off rows (K0 territory)
    # every pair of two residual-row mechanisms (near or not), a sample of the near pairs with one residual-row
    # member, and a sample of the other near pairs with a member in the hand-off rows (K0 territory)
    CT = np.flatnonzero(ctm)
    both = [(int(min(x, y)), int(max(x, y))) for i_, x in enumerate(CT) for y in CT[i_ + 1:]]
    one = [pp for pp in near_ho if (ctm[pp[0]] != ctm[pp[1]])]
    rest = [pp for pp in near_ho if not (ctm[pp[0]] or ctm[pp[1]])]
    none_ = int(a[a.index('--near-one') + 1]) if '--near-one' in a else 15000
    nrest = int(a[a.index('--near-rest') + 1]) if '--near-rest' in a else 5000
    nall1 = len(one); nallr = len(rest)
    if len(one) > none_:
        pick = rng.choice(len(one), none_, replace=False); one = [one[i] for i in sorted(pick)]
    if len(rest) > nrest:
        pick = rng.choice(len(rest), nrest, replace=False); rest = [rest[i] for i in sorted(pick)]
    print('pairs of two residual-row mechanisms %d (all); near pairs with one residual-row member %d of %d sampled; '
          'other near pairs with a hand-off member %d of %d sampled' % (len(both), len(one), nall1, len(rest), nallr),
          flush=True)
    near = sorted(set(both) | set(one) | set(rest))
    far = set()
    nL = len(L)
    while len(far) < nfar:
        j, k = rng.choice(L, 2, replace=False)
        j, k = int(min(j, k)), int(max(j, k))
        if (j, k) not in far:
            far.add((j, k))
    far -= set(near)
    pairs = near + sorted(far)
    print('setup %.0fs; r = %d; X model %d mechanisms (%d late, %d touching a residual row); hand-off counter %s' % (
        time.time() - t0, H.r, M, nL, int(ctm.sum()), dict(J.cnt)), flush=True)
    print('part A: %d near pairs with a member in the hand-off rows, %d random far late pairs' % (len(near), len(far)),
          flush=True)
    P = np.array(pairs, dtype=np.int64)
    syn = np.zeros((len(P), nd), dtype=np.uint8)
    for i, (j, k) in enumerate(P):
        syn[i, rows[j]] ^= 1
        syn[i, rows[k]] ^= 1
    truth = obs[P[:, 0]] ^ obs[P[:, 1]]
    rw = syn[:, cat_row].sum(axis=1)
    rejp = syn[:, bad_row].any(axis=1)
    dec = np.flatnonzero(~rejp & (rw <= 2))
    pred = np.zeros(len(P), np.uint8); W = np.full((len(P), 2), np.inf); c0 = np.full(len(P), -1, np.int64)
    nc = np.full(len(P), -1, np.int64)
    pr_, W_, c_, n_, nu = decode_rule(J, ctm, syn[dec], Wcut, tag='A')
    pred[dec] = pr_; W[dec] = W_; c0[dec] = c_; nc[dec] = n_
    light = W.min(axis=1) <= Wcut
    k0 = ~rejp & (rw == 0) & light
    k1 = ~rejp & ((rw == 0) | ((rw <= 2) & (nc >= 0) & (nc <= 1) & (c0 == pred))) & light
    nn = len(near)
    for name, acc in (('K0', k0), ('K1', k1)):
        fail = acc & (pred != truth)
        print('part A %s: near pairs %d (accepted %d, nonzero residual accepted %d), FAILED %d; far pairs %d '
              '(accepted %d), FAILED %d' % (name, nn, int(acc[:nn].sum()), int((acc & (rw > 0))[:nn].sum()),
                                           int(fail[:nn].sum()), len(P) - nn, int(acc[nn:].sum()), int(fail[nn:].sum())),
              flush=True)
        for i in np.flatnonzero(fail)[:8]:
            j, k = P[i]
            print('   failing pair: rows %s o%d w%.1f + rows %s o%d w%.1f; res w %d ncat %d W %s' % (
                list(rows[j]), obs[j], hg.w[j], list(rows[k]), obs[k], hg.w[k], rw[i], nc[i], np.round(W[i], 1)))
    print('part A: %d unique syndromes decoded, %.0fs' % (nu, time.time() - t0), flush=True)
    # ---------------------------------------------------------------- part B
    cls = H.cls; ndet = len(cls)
    sec = np.array(H.meta['det_sector'])
    tgtZ = (cls == 'TGT') & (sec == 'Z')
    is_cat = cls == 'CAT'; is_src = np.isin(cls, ['SRC0', 'SRC', 'SRCF'])
    dem = H.sim_c.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    allm = []
    for inst in dem.flattened():
        if inst.type != 'error':
            continue
        ds = set(); ob = set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                ds ^= {t.val}
            elif t.is_logical_observable_id():
                ob ^= {t.val}
        allm.append((tuple(sorted(ds)), tuple(sorted(ob))))
    pats = jointdec.cat_patterns(H)
    for j in range(H.r):
        for (flips, ph) in sorted(pats):
            if ph:
                d, o = jointdec.inject_response(H, j, zq=(0,))
                allm.append((tuple(d), tuple(o)))
    T = [i for i, (d, o) in enumerate(allm) if any(tgtZ[x] for x in d) and any(is_cat[x] for x in d)]
    C = [i for i, (d, o) in enumerate(allm) if (any(is_cat[x] for x in d) or any(is_src[x] and x not in H.i_srcf
                                                                                   for x in d))
         and not any(tgtZ[x] for x in d)]
    pb = [(t, m) for t in T for m in C] + [(t, u) for i_, t in enumerate(T) for u in T[i_ + 1:]]
    if len(pb) > bmax:
        pick = rng.choice(len(pb), bmax, replace=False)
        pb = [pb[i] for i in sorted(pick)]
    print('part B: %d column crossings, %d cat or source faults, %d pairs' % (len(T), len(C), len(pb)), flush=True)
    D = np.zeros((len(pb), ndet), dtype=np.uint8); O = np.zeros(len(pb), np.uint8)
    for k, (i, j) in enumerate(pb):
        for x in allm[i][0]:
            D[k, x] ^= 1
        for x in allm[j][0]:
            D[k, x] ^= 1
        O[k] = int(0 in allm[i][1]) ^ int(0 in allm[j][1])
    pXt, _, labs = H.dec.decode(D, 'Z')
    resb = (labs != D[:, H.i_cat]).astype(np.uint8)
    rwb = resb.sum(axis=1)
    dpz = np.zeros((len(pb), len(H.HZ)), np.uint8); dpx = np.zeros((len(pb), len(H.HX)), np.uint8)
    dpz[:, H.c_src0] = D[:, H.i_src0]; dpx[:, H.c_srcf] = D[:, H.i_srcf]
    synb = J.syndromes([[] for _ in range(len(pb))], D, dpz, dpx, labs)['X']
    dec = np.flatnonzero(rwb <= 2)
    predb = np.zeros(len(pb), np.uint8); Wb = np.full((len(pb), 2), np.inf); c0b = np.full(len(pb), -1, np.int64)
    ncb = np.full(len(pb), -1, np.int64)
    pr_, W_, c_, n_, nu = decode_rule(J, ctm, synb[dec], Wcut, tag='B')
    predb[dec] = pr_; Wb[dec] = W_; c0b[dec] = c_; ncb[dec] = n_
    lightb = Wb.min(axis=1) <= Wcut
    k0b = (rwb == 0) & lightb
    k1b = ((rwb == 0) | ((rwb <= 2) & (ncb >= 0) & (ncb <= 1) & (c0b == predb))) & lightb
    corr = (O ^ pXt ^ predb) == 0
    for name, acc in (('K0', k0b), ('K1', k1b)):
        fail = acc & ~corr
        print('part B %s: pairs %d, accepted %d (nonzero residual %d), FAILED %d' % (
            name, len(pb), int(acc.sum()), int((acc & (rwb > 0)).sum()), int(fail.sum())), flush=True)
        for k in np.flatnonzero(fail)[:8]:
            i, j = pb[k]
            print('   failing pair: %s + %s; res %s ncat %d pXt %d pXs %d W %s' % (
                [(x, str(cls[x])) for x in allm[i][0]][:8], [(x, str(cls[x])) for x in allm[j][0]][:8],
                resb[k].tolist(), ncb[k], pXt[k], predb[k], np.round(Wb[k], 1)))
    print('part B: %d unique syndromes; time %.0fs' % (nu, time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
