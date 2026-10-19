"""Pair test of the joint source decoder (agent B_handoff2).

The two sectors of the joint decoder are decoded independently, so a pair of faults fails only if it fails in one
sector, and in that sector a fault acts through its merged mechanism of the extended model (rows, observable).  We
therefore decode, per sector, pairs of distinct mechanisms of the extended model (pass and hand-off mechanisms with
identical rows and observable are one mechanism).  A pair is rejected if it flips a post-selected pass detector or
lambda, if it leaves a nonzero cat-parity residual (the label check: source faults alone give the target decoder no
crossing), or if its lightest explanation is heavier than W.  Otherwise it must decode to its observable.

Pairs decoded: every pair of 'late' mechanisms (touching the final pass round, the last noisy pass round or a
hand-off slice) whose row sets intersect or are joined by one mechanism of the model, and a random sample of the
remaining late pairs (decided by the sum of the single decodes when the decoder is local, checked here directly).
    python3 val_pairs_joint.py <pir> <q> [W] [--far N] [--tables DIR]
"""
import os, sys, time, collections
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import hsim, jointdec


def main():
    a = sys.argv[1:]
    pir = a[0]; q = float(a[1]); Wcut = float(a[2]) if len(a) > 2 and not a[2].startswith('--') else 20.0
    nfar = int(a[a.index('--far') + 1]) if '--far' in a else 20000
    nnear_max = int(a[a.index('--near') + 1]) if '--near' in a else 60000
    base = os.environ.get('B_BASE', os.path.dirname(HERE))
    tdir = a[a.index('--tables') + 1] if '--tables' in a else os.path.join(base, 'tables')
    t0 = time.time()
    H = hsim.Handoff(pir, os.path.join(base, 'circ'), verbose=False)
    J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
    print('setup %.0fs' % (time.time() - t0), flush=True)
    rng = np.random.default_rng(5)
    sectors = a[a.index('--sectors') + 1] if '--sectors' in a else 'XZ'
    for s in sectors:
        hg = J.hg[s]
        nd = hg.nd
        dr = np.array(J.dround[s])
        pid = J.base[s]['pir_ids']
        bad_row = np.zeros(nd, bool)
        for i in range(len(pid)):
            if pid[i] >= 0 and 'PS' in J.A.tags[int(pid[i])]:
                bad_row[i] = True
        if hg.lam_row is not None:
            bad_row[hg.lam_row] = True
        cat_row = np.zeros(nd, bool)
        if s == 'X':
            cat_row[J.cat_rows] = True
        Rfin = int(dr[J.base[s]['finrows'][0]])
        late_round = Rfin - 2 if s == 'X' else Rfin - 1        # X: last noisy Z round (1); Z: last noisy X round (2)
        mech = hg.mech
        M = len(mech)
        rows = [np.array(dd, dtype=np.int64) for (dd, o), p in mech]
        obs = np.array([o for (dd, o), p in mech], dtype=np.uint8)
        late = np.array([len(r) > 0 and dr[r].max() >= late_round and not bad_row[r].any() for r in rows])
        L = np.flatnonzero(late)
        # neighbourhoods: rows -> mechanisms
        by_row = collections.defaultdict(list)
        for j in L:
            for x in rows[j]:
                by_row[int(x)].append(j)
        nbr_rows = {}
        for j in L:
            nr = set(int(x) for x in rows[j])
            ext = set(nr)
            for x in nr:
                for k in by_row[x]:
                    ext.update(int(y) for y in rows[k])
            nbr_rows[j] = ext
        near = set()
        for j in L:
            cand = set()
            for x in nbr_rows[j]:
                cand.update(by_row[x])
            for k in cand:
                if k > j:
                    near.add((j, k))
        # keep the near pairs with a member at the final slice or later (the part the hand-off changes), sampled
        # down to --near pairs (all of them if fewer)
        fin_or_later = np.array([len(r) > 0 and dr[r].max() >= Rfin for r in rows])
        near = sorted(pp for pp in near if fin_or_later[pp[0]] or fin_or_later[pp[1]])
        nnear_all = len(near)
        if len(near) > nnear_max:
            pick = rng.choice(len(near), nnear_max, replace=False)
            near = sorted(near[i] for i in pick)
        print('sector %s: %d near pairs with a member at the final slice or later, %d decoded' % (
            s, nnear_all, len(near)), flush=True)
        nL = len(L)
        allp = nL * (nL - 1) // 2
        far = set()
        tries = 0
        while len(far) < min(nfar, allp - len(near)) and tries < 50 * nfar:
            tries += 1
            j, k = rng.choice(L, 2, replace=False)
            j, k = min(j, k), max(j, k)
            if (j, k) not in far and j != k:
                far.add((j, k))
        far -= set(near)
        pairs = near + sorted(far)
        print('sector %s: %d mechanisms, %d late, %d late pairs, %d near pairs, %d random far pairs' % (
            s, M, nL, allp, len(near), len(far)), flush=True)
        P = np.array(pairs, dtype=np.int64)
        syn = np.zeros((len(P), nd), dtype=np.uint8)
        for i, (j, k) in enumerate(P):
            syn[i, rows[j]] ^= 1
            syn[i, rows[k]] ^= 1
        truth = obs[P[:, 0]] ^ obs[P[:, 1]]
        rej_cat = syn[:, cat_row].any(axis=1)
        dec = np.flatnonzero(~rej_cat)
        t1 = time.time()
        pred = np.zeros(len(P), np.uint8); Wmin = np.zeros(len(P))
        B = 20000
        for b0 in range(0, len(dec), B):
            ii = dec[b0:b0 + B]
            pr, pw, W, Z = J.decode(syn[ii], s, skip_w=40.0)
            pred[ii] = pr; Wmin[ii] = W.min(axis=1)
            print('   %d / %d decoded, %.0fs' % (b0 + len(ii), len(dec), time.time() - t1), flush=True)
        heavy = Wmin > Wcut
        acc = ~rej_cat & ~heavy
        fail = acc & (pred != truth)
        nn = len(near)
        print('sector %s: near pairs %d: rejected by the label check %d, heavy %d, FAILED %d; far pairs %d: FAILED %d '
              '(%.0fs)' % (s, nn, int(rej_cat[:nn].sum()), int((heavy & ~rej_cat)[:nn].sum()), int(fail[:nn].sum()),
                           len(P) - nn, int(fail[nn:].sum()), time.time() - t1), flush=True)
        for i in np.flatnonzero(fail)[:8]:
            j, k = P[i]
            print('   failing pair: rows %s o%d w%.1f + rows %s o%d w%.1f' % (
                list(rows[j]), obs[j], hg.w[j], list(rows[k]), obs[k], hg.w[k]))
    print('time %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
