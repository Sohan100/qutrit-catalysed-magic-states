"""Final-slice tests of the hand-off's Z sector with the gauge checks Xbar_2..6 (agent R4H, after R2K zslice_tests.py).

Single-slice mechanisms of the final Z slice (pass final-window faults and every source Z fault of the hand-off) with
extended footprint (D'_X bits, gauge bits).  Counts
  strict:  sets of k <= 5 mechanisms with zero extended footprint that flip xi (undetectable Z-path logicals);
  Z1G:     sets of k = 2..4 mechanisms whose extended footprint equals that of a single mechanism m (or zero) and
           whose label differs from m's (accepted failures of the single-fault rule), and k = 1 pairs of singles with
           equal extended footprints and different labels;
  Z1 (no gauge): the same with D'_X bits only and the single data columns (R2K's test, for reference).
    python3 zslice_gauge.py <pir> <q> <tables_dir> <circ_dir> [kmax_strict]"""
import os, sys, time, collections, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.environ.setdefault('JOINT_SECTORS', 'Z')
import numpy as np
import hsim, jointdec
pir, q, tdir, circ = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4]
kS = int(sys.argv[5]) if len(sys.argv) > 5 else 5
t0 = time.time()
H = hsim.Handoff(pir, circ, verbose=False)
J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
print('setup %.0fs; gauge conflicts %s; Z model %s' % (time.time() - t0, J.gauge_conflict, J.notes.get('Z')), flush=True)
sd = J.sd['Z']
dr = np.array(J.dround['Z']); fr = J.base['Z']['finrows']
rfin = int(dr[fr[0]])
single = sd.single[rfin]
NB = len(sd.rows_of[rfin])
idx = np.array([j for (j, _, _) in single], np.int64)
fp = np.array([f for (_, f, _) in single], np.int64)
lab = np.array([l for (_, _, l) in single], np.int64)
gl = J.Lg[idx]
efp = fp | (gl << NB)
pr = J.hg['Z'].p[idx]
n = len(single)
passkeys = set((tuple(int(x) for x in dd), int(o)) for (dd, o), p in J.A.dec['Z'].mech)
org = np.array(['P' if (tuple(int(x) for x in J.hg['Z'].mech[j][0][0]), int(J.hg['Z'].mech[j][0][1])) in passkeys
                else 'H' for j in idx])
print('final slice: %d single-slice mechanisms (%d pass keys, %d hand-off only), %d footprint bits, %d with gauge flips'
      % (n, (org == 'P').sum(), (org == 'H').sum(), NB, int((gl != 0).sum())), flush=True)
bit_of_row = {int(row): b for b, row in enumerate(sd.rows_of[rfin])}
HX = np.array(H.HX, dtype=np.uint8)
cols = {}
for qd in range(HX.shape[1]):
    f = 0
    for a in np.flatnonzero(HX[:, qd]):
        f |= 1 << bit_of_row[int(fr[a])]
    cols[f] = qd
res = {}
for mode in ('gauge', 'nogauge'):
    key = efp if mode == 'gauge' else fp
    # targets: zero and the footprint of every single mechanism (gauge) or every column (nogauge, R2K's Z1 rule)
    tlab = collections.defaultdict(set)
    if mode == 'gauge':
        for a in range(n):
            tlab[int(key[a])].add(int(lab[a]))
    else:
        for f in cols:
            for a in range(n):
                if int(fp[a]) == f:
                    tlab[f].add(int(lab[a]))
    out = collections.defaultdict(lambda: dict(n=0, p=0.0, org=collections.Counter()))
    def acc(kind, k, members, p):
        d = out[(kind, k)]; d['n'] += 1; d['p'] += p; d['org'][''.join(sorted(org[list(members)]))] += 1
    # k = 1: equal targets with two labels
    for f, ls in tlab.items():
        if len(ls) > 1:
            acc('ambiguous_target', 1, (), 0.0)
    singles_by = collections.defaultdict(list)
    for a in range(n):
        singles_by[int(key[a])].append(a)
    pairs = collections.defaultdict(list)
    for a in range(n):
        for b in range(a + 1, n):
            pairs[int(key[a] ^ key[b])].append((a, b))
    def bad_label(f, L):
        """a set with key f and label L: strict failure if f == 0 and L == 1; single-rule failure if f is a target and
        L is not among the target's labels (for f == 0 the target label is 0)."""
        if f == 0:
            return L == 1
        ls = tlab.get(f)
        return ls is not None and L not in ls
    # k = 1 against zero
    for a in singles_by.get(0, []):
        if lab[a] == 1: acc('fail', 1, (a,), pr[a])
    # k = 2
    for f, lst in pairs.items():
        if f != 0 and f not in tlab: continue
        for (a, b) in lst:
            if bad_label(f, int(lab[a] ^ lab[b])): acc('fail', 2, (a, b), pr[a] * pr[b])
    print(mode, 'k<=2 done %.0fs' % (time.time() - t0), flush=True)
    # k = 3: single + pair
    seen = set()
    targets = [0] + [f for f in tlab]
    for c in range(n):
        for f in targets:
            for (a, b) in pairs.get(int(key[c]) ^ f, ()):
                if c in (a, b): continue
                t = tuple(sorted((a, b, c)))
                if (t, f) in seen: continue
                seen.add((t, f))
                if bad_label(f, int(lab[a] ^ lab[b] ^ lab[c])): acc('fail', 3, t, pr[a] * pr[b] * pr[c])
    print(mode, 'k=3 done %.0fs' % (time.time() - t0), flush=True)
    # k = 4: pair + pair
    seen = set()
    for k2, lst in pairs.items():
        for f in targets:
            other = pairs.get(k2 ^ f)
            if not other: continue
            for (a, b) in lst:
                for (c, d) in other:
                    if len({a, b, c, d}) < 4: continue
                    t = tuple(sorted((a, b, c, d)))
                    if (t, f) in seen: continue
                    seen.add((t, f))
                    if bad_label(f, int(lab[a] ^ lab[b] ^ lab[c] ^ lab[d])): acc('fail', 4, t, pr[a] * pr[b] * pr[c] * pr[d])
    print(mode, 'k=4 done %.0fs' % (time.time() - t0), flush=True)
    # k = 5 strict only: triple + pair with zero key
    if kS >= 5:
        seen5 = set()
        for a in range(n):
            for b in range(a + 1, n):
                for c in range(b + 1, n):
                    f3 = int(key[a] ^ key[b] ^ key[c])
                    for (x, y) in pairs.get(f3, ()):
                        if len({a, b, c, x, y}) < 5: continue
                        t = tuple(sorted((a, b, c, x, y)))
                        if t in seen5: continue
                        seen5.add(t)
                        if int(lab[a] ^ lab[b] ^ lab[c] ^ lab[x] ^ lab[y]) == 1:
                            acc('strict5', 5, t, pr[a] * pr[b] * pr[c] * pr[x] * pr[y])
        print(mode, 'k=5 done %.0fs' % (time.time() - t0), flush=True)
    # k = 6 strict (gauge mode only, as a check that the enumeration finds the minimal logicals): triple + triple
    if mode == 'gauge' and kS >= 6:
        import itertools
        trip = collections.defaultdict(list)
        for t in itertools.combinations(range(n), 3):
            trip[int(key[t[0]] ^ key[t[1]] ^ key[t[2]])].append(t)
        seen6 = set()
        for kk3, lst in trip.items():
            for t1 in lst:
                for t2 in lst:
                    if t2 <= t1: continue
                    u = set(t1) | set(t2)
                    if len(u) < 6: continue
                    tt = tuple(sorted(u))
                    if tt in seen6: continue
                    seen6.add(tt)
                    if int(np.bitwise_xor.reduce(lab[list(tt)])) == 1:
                        acc('strict6', 6, tt, float(np.prod(pr[list(tt)])))
        print(mode, 'k=6 done %.0fs' % (time.time() - t0), flush=True)
    res[mode] = {'%s_k%d' % kk: dict(n=v['n'], p=v['p'], org=dict(v['org'])) for kk, v in sorted(out.items())}
    for kk, v in sorted(out.items()):
        print('  %-8s %s k=%d: %d sets, sum prod p %.3g, origins %s' % (mode, kk[0], kk[1], v['n'], v['p'],
                                                                         dict(v['org'].most_common(5))), flush=True)
    print('  %s: targets %d' % (mode, len(tlab)), flush=True)
json.dump(res, open(os.path.join(circ, 'zslice_gauge_%s.json' % os.path.basename(pir)[:-4]), 'w'), indent=1)
print('time %.0fs' % (time.time() - t0))
