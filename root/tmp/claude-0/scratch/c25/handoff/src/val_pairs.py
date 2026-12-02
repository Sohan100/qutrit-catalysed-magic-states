"""Validation (d) of the hand-off (agent G12): pairs of faults around the target column and the cats.

Every fault class of the hand-off (stim's error model of the 'sim' circuit, decompose_errors=False, plus every
verified-cat fault injected at each repetition as in val_single.py) is one row.  A pair passes the strict source
detectors only if both rows have the same strict source signature, so its source part cancels and the pass decoder
sees nothing.  The production decoder decides a pair under both rules: it passes if the rule rejects it or both
observables come out right.

Each row alone gives the decoder's cat-parity labels, its prediction and so its cat mismatch v (cat parities xor
labels) and prediction error e.  When the matching of a pair is the union of the two single matchings, the pair is
accepted by the better rule iff v_a = v_b and fails iff in addition e_a != e_b, so we count those pairs over all rows.
The matching couples two rows only when their target defects are close.  We therefore decode explicitly
    every pair inside a non-empty source signature,
    every pair of a risky row (v != 0 or e != 0, a row that one fault alone does not get through) with a zone row or
        another risky row, at any distance,
    a random sample of pairs of a zone row with a row whose target Z detectors lie within 2 edges of its own,
where the zone holds the rows on a cat parity, on a Z check of the target next to the column up to the first round
after CZ_r, or delivered by a cat factory.  A random sample of far pairs checks that their decoding is the union.
    python3 val_pairs.py <pir> [--near N] [--far N]"""
import collections, os, sys, time
import numpy as np
import stim
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hcodes, hsim


def rows_of(H):
    dem = H.sim_c.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    rows = set()
    for inst in dem.flattened():
        if inst.type != 'error':
            continue
        ds = tuple(sorted(t.val for t in inst.targets_copy() if t.is_relative_detector_id()))
        ob = tuple(sorted(t.val for t in inst.targets_copy() if t.is_logical_observable_id()))
        rows.add((ds, ob, 0))
    fac = H.catf.copy(); N = H.N
    for i in range(1, N):
        fac.append('MPP', [stim.target_z(0), stim.target_combiner(), stim.target_z(i)])
        fac.append('OBSERVABLE_INCLUDE', [stim.target_rec(-1)], i - 1)
    tg = []
    for i in range(N):
        tg += [stim.target_x(i), stim.target_combiner()]
    fac.append('MPP', tg[:-1]); fac.append('OBSERVABLE_INCLUDE', [stim.target_rec(-1)], N - 1)
    fmech = set()
    for inst in fac.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True).flattened():
        if inst.type != 'error' or any(t.is_relative_detector_id() for t in inst.targets_copy()):
            continue
        ob = tuple(sorted(t.val for t in inst.targets_copy() if t.is_logical_observable_id()))
        if ob:
            fmech.add(ob)
    circ, npre, seg = H.noiseless_c, H.npre_n, H.seg_n
    for j in range(H.r):
        for ob in sorted(fmech):
            sim = stim.FlipSimulator(batch_size=1, num_qubits=H.nq, seed=3, disable_stabilizer_randomization=True)
            sim.do(circ[:npre]); cur = npre
            for jj, s in enumerate(seg):
                sim.do(circ[cur:s]); cur = s
                if jj == j:
                    for o in ob:
                        if o < N - 1:
                            sim.broadcast_pauli_errors(pauli='X', mask=np.eye(H.nq, 1, -int(H.cq[o + 1]), dtype=bool))
                        else:
                            sim.broadcast_pauli_errors(pauli='Z', mask=np.eye(H.nq, 1, -int(H.cq[0]), dtype=bool))
            sim.do(circ[cur:])
            rows.add((tuple(np.flatnonzero(sim.get_detector_flips()[:, 0]).tolist()),
                      tuple(np.flatnonzero(sim.get_observable_flips()[:, 0]).tolist()), 1))
    return sorted(rows)


def main():
    pir = sys.argv[1]
    nnear = int(sys.argv[sys.argv.index('--near') + 1]) if '--near' in sys.argv else 1000000
    nsample = int(sys.argv[sys.argv.index('--far') + 1]) if '--far' in sys.argv else 100000
    t0 = time.time()
    H = hsim.Handoff(pir, os.environ.get('HANDOFF_CIRC', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/circ'), verbose=False)
    cls = H.cls; sec = np.array(H.meta['det_sector']); nd = len(cls)
    tgt = hcodes.target_code(15)
    THZ = np.array(tgt['HZ'], dtype=np.uint8)
    col = set(H.meta['target_col'])
    colplaq = set(a for a in range(len(THZ)) if any(q in col for q in np.flatnonzero(THZ[a])))
    dz = H.dec.idx['Z']; dx = H.dec.idx['X']
    zl = {int(d): i for i, d in enumerate(dz)}; xl = {int(d): i for i, d in enumerate(dx)}
    nZ, nX = len(dz), len(dx)
    zone_det = np.zeros(nZ, bool)
    for i in range(nZ):
        rnd, a = divmod(i, len(THZ))           # Z detectors from the second round on, then the final readout
        if a in colplaq and rnd + 2 <= H.r + 1:
            zone_det[i] = True
    catpos = {int(d): k for k, d in enumerate(H.i_cat)}
    ncat = len(H.i_cat)
    issrc = (cls == 'SRC') | (cls == 'SRC0') | (cls == 'SRCF')
    rows = rows_of(H)
    R = len(rows)
    zs, xs, sig = [], [], []
    catm = np.zeros(R, np.int64); O = np.zeros((R, 2), np.uint8); zone = np.zeros(R, bool)
    for k, (ds, ob, isfac) in enumerate(rows):
        zs.append(np.array([zl[d] for d in ds if d in zl], np.int64))
        xs.append(np.array([xl[d] for d in ds if d in xl], np.int64))
        for d in ds:
            if d in catpos:
                catm[k] ^= 1 << catpos[d]
        sig.append(tuple(d for d in ds if issrc[d]))
        for o in ob:
            O[k, o] = 1
        zone[k] = bool(isfac) or catm[k] != 0 or bool(zone_det[zs[-1]].any() if len(zs[-1]) else False)

    def decode(pp):
        n = len(pp)
        SZ = np.zeros((n, nZ), np.uint8); SX = np.zeros((n, nX), np.uint8)
        for i, (a, b) in enumerate(pp):
            SZ[i, zs[a]] ^= 1; SX[i, xs[a]] ^= 1
            if b >= 0:
                SZ[i, zs[b]] ^= 1; SX[i, xs[b]] ^= 1
        pX, _, lab = H.dec.sec['Z'].decode(SZ)
        pZ = np.zeros(n, np.uint8)
        nzx = np.flatnonzero(SX.any(1))
        if len(nzx):
            pZ[nzx] = H.dec.sec['X'].decode(SX[nzx])[0]
        labm = (lab.astype(np.int64) << np.arange(ncat)[None, :]).sum(1)
        return pX, pZ, labm

    def judge(pp, pX, pZ, labm):
        a, b = pp[:, 0], pp[:, 1]
        cm = catm[a] ^ np.where(b >= 0, catm[np.maximum(b, 0)], 0)
        Ob = O[a] ^ np.where((b >= 0)[:, None], O[np.maximum(b, 0)], 0)
        corr = ((Ob[:, 0] ^ pX) == 0) & ((Ob[:, 1] ^ pZ) == 0)
        return {'simple': (cm == 0) & (labm == 0), 'better': labm == cm}, corr

    # single rows
    singles = np.stack([np.arange(R), -np.ones(R, np.int64)], 1)
    pX1, pZ1, lab1 = decode(singles)
    v = lab1 ^ catm                          # cat mismatch of the row alone
    e = ((pX1 ^ O[:, 0]).astype(np.int64) << 1) | (pZ1 ^ O[:, 1])
    # Z-graph neighbourhoods (2 edges) for the near pairs
    adj = [set() for _ in range(nZ)]
    for k in range(R):
        z = zs[k]
        for i in range(len(z)):
            for j in range(i + 1, len(z)):
                adj[z[i]].add(int(z[j])); adj[z[j]].add(int(z[i]))
    byz = collections.defaultdict(list)
    for k in range(R):
        for d in zs[k]:
            byz[int(d)].append(k)
    def ball(srcs, depth=2):
        seen = set(int(s) for s in srcs); fr = set(seen)
        for _ in range(depth):
            nx_ = set()
            for u in fr:
                nx_ |= adj[u]
            nx_ -= seen; seen |= nx_; fr = nx_
        return seen
    groups = collections.defaultdict(list)
    for k in range(R):
        groups[sig[k]].append(k)
    keys = []
    for s_, g in groups.items():
        if s_:
            g = np.array(g, np.int64)
            ii, jj = np.triu_indices(len(g), 1)
            keys.append(g[ii] * R + g[jj])
    empty_mask = np.zeros(R, bool); empty_mask[groups.get((), [])] = True
    risky = empty_mask & ((v != 0) | (e != 0))
    zone_rows = np.flatnonzero(empty_mask & zone)
    zr = np.flatnonzero(empty_mask & (zone | risky))
    for a in np.flatnonzero(risky):
        pb = zr[zr != a]
        keys.append(np.minimum(pb, a) * R + np.maximum(pb, a))
    # random near pairs of a zone row
    rng0 = np.random.default_rng(11)
    nb = []
    for a in rng0.choice(zone_rows, min(nnear, 50 * len(zone_rows)) // 50 if len(zone_rows) else 0, replace=False) \
            if len(zone_rows) else []:
        partners = set()
        if len(zs[a]):
            for d in ball(zs[a]):
                partners.update(byz[d])
        pb = np.array(sorted(partners), np.int64)
        pb = pb[empty_mask[pb] & (pb != a)] if len(pb) else pb
        if len(pb):
            pick = rng0.choice(pb, min(50, len(pb)), replace=False)
            nb.append(np.minimum(pick, a) * R + np.maximum(pick, a))
    if nb:
        keys.append(np.concatenate(nb))
    K = np.unique(np.concatenate(keys)) if keys else np.zeros(0, np.int64)
    P = np.stack([K // R, K % R], 1)
    print('   risky rows %d, zone rows %d' % (int(risky.sum()), len(zone_rows)), flush=True)
    print('%s: r = %d, %d fault classes (%d in the zone), %d source signatures, %d pairs decoded explicitly '
          '(setup %.0f s)' % (os.path.basename(pir), H.r, R, int(zone.sum()), len(groups), len(P), time.time() - t0),
          flush=True)

    fails = {'simple': [], 'better': []}; nacc = {'simple': 0, 'better': 0}
    # the decoders see only the target syndrome: decode each distinct pair of row syndromes once
    sid = {}; rs = np.zeros(R, np.int64)
    for k in range(R):
        key = (zs[k].tobytes(), xs[k].tobytes())
        rs[k] = sid.setdefault(key, len(sid))
    rep = np.zeros(len(sid), np.int64)
    rep[rs[::-1]] = np.arange(R)[::-1]          # one representative row per syndrome
    sa = np.minimum(rs[P[:, 0]], rs[P[:, 1]]); sb = np.maximum(rs[P[:, 0]], rs[P[:, 1]])
    SK, inv = np.unique(sa * len(sid) + sb, return_inverse=True)
    SP = np.stack([rep[SK // len(sid)], rep[SK % len(sid)]], 1)
    same = (SK // len(sid)) == (SK % len(sid))
    print('   %d distinct row syndromes, %d distinct pair syndromes to decode' % (len(sid), len(SP)), flush=True)
    dX = np.zeros(len(SP), np.uint8); dZ = np.zeros(len(SP), np.uint8); dL = np.zeros(len(SP), np.int64)
    Bs = 20000; t1 = time.time()
    for b0 in range(0, len(SP), Bs):
        q = SP[b0:b0 + Bs].copy()
        q[same[b0:b0 + Bs], 1] = -1                 # identical syndromes cancel: decode the empty syndrome

        pX, pZ, labm = decode(q)
        if same[b0:b0 + Bs].any():
            ii = np.flatnonzero(same[b0:b0 + Bs])
            pX[ii] = 0; pZ[ii] = 0; labm[ii] = 0
        dX[b0:b0 + Bs] = pX; dZ[b0:b0 + Bs] = pZ; dL[b0:b0 + Bs] = labm
        if (b0 // Bs) % 25 == 0:
            print('   %d / %d pair syndromes, %.0f s' % (b0 + len(q), len(SP), time.time() - t1), flush=True)
    pX, pZ, labm = dX[inv], dZ[inv], dL[inv]
    acc, corr = judge(P, pX, pZ, labm)
    for rule in acc:
        nacc[rule] += int(acc[rule].sum())
        fails[rule] += [tuple(int(x) for x in P[i]) for i in np.flatnonzero(acc[rule] & ~corr)]
    for rule in ('simple', 'better'):
        print('explicit pairs, rule %-6s: %d accepted, FAILED %d' % (rule, nacc[rule], len(fails[rule])), flush=True)
        for (a, b) in fails[rule][:6]:
            show = lambda k: [(int(d), str(cls[d]) + ('/' + str(sec[d]) if cls[d] == 'TGT' else '')) for d in rows[k][0]][:6]
            print('   failing pair: %s obs %s + %s obs %s' % (show(a), rows[a][1], show(b), rows[b][1]))
    # far pairs inside the empty signature: decided by the rows alone
    E = np.flatnonzero(empty_mask)
    bad_far = {'simple': 0, 'better': 0}
    keyb = collections.defaultdict(collections.Counter); keys = collections.defaultdict(collections.Counter)
    for k in E:
        keyb[int(v[k])][int(e[k])] += 1
        keys[(int(catm[k]), int(lab1[k]))][int(e[k])] += 1
    for cnt in keyb.values():
        if len(cnt) > 1:
            tot = sum(cnt.values()); bad_far['better'] += (tot * tot - sum(c * c for c in cnt.values())) // 2
    for cnt in keys.values():
        if len(cnt) > 1:
            tot = sum(cnt.values()); bad_far['simple'] += (tot * tot - sum(c * c for c in cnt.values())) // 2
    print('far pairs that the single rows would let fail: simple %d, better %d (this counts near ones too)' % (
        bad_far['simple'], bad_far['better']), flush=True)
    # independence check on random far pairs
    rng = np.random.default_rng(7)
    a = rng.choice(E, nsample); b = rng.choice(E, nsample)
    ok = (a != b) & ~np.isin(np.minimum(a, b) * R + np.maximum(a, b), K)
    pp = np.stack([a[ok], b[ok]], 1)
    mism = 0; nfail = {'simple': 0, 'better': 0}
    for b0 in range(0, len(pp), Bs):
        q = pp[b0:b0 + Bs]
        pX, pZ, labm = decode(q)
        pred_ind = ((pX1[q[:, 0]] ^ pX1[q[:, 1]]) == pX) & ((pZ1[q[:, 0]] ^ pZ1[q[:, 1]]) == pZ) & \
                   ((lab1[q[:, 0]] ^ lab1[q[:, 1]]) == labm)
        mism += int((~pred_ind).sum())
        acc, corr = judge(q, pX, pZ, labm)
        for rule in acc:
            nfail[rule] += int((acc[rule] & ~corr).sum())
    print('random far pairs: %d decoded, %d differ from the sum of the single rows, failures simple %d better %d' % (
        len(pp), mism, nfail['simple'], nfail['better']), flush=True)
    print('time %.0f s' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
