"""Final-slice tests of the hand-off's Z sector (agent R2K).

The destructive MX readout is the only Z-sector measurement after the pass's last noisy X round, so every source Z
fault of the hand-off (and every final-window Z fault of the pass) is a single-slice mechanism of that final slice.
With the joint model's mechanisms (stim error model of the hand-off + pass mirror model), this script counts
  strict rule (D'_X = 0):    undetectable odd sets (zero footprint, flips xi) of k = 1..5 mechanisms;
  Z1 rule (D'_X zero or one column of H_X, decoded): sets of k = 1..4 mechanisms whose footprint is one column and whose
                             label differs from the final-slice decoder's prediction for that footprint;
and the summed probability of each family (product of the member probabilities).
    python3 zslice_tests.py <code_dir> <circ_dir> <tables_dir> <pir> <q> [kmax_strict] [kmax_z1]"""
import os, sys, time, collections, itertools, json
import numpy as np
code, circ, tdir, pir, q = sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4], float(sys.argv[5])
kS = int(sys.argv[6]) if len(sys.argv) > 6 else 5
kZ = int(sys.argv[7]) if len(sys.argv) > 7 else 4
sys.path.insert(0, code)
import hsim, jointdec
t0 = time.time()
H = hsim.Handoff(pir, circ, verbose=False)
J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
sd = J.sd['Z']
dr = np.array(J.dround['Z']); fr = J.base['Z']['finrows']
rfin = int(dr[fr[0]])
single = sd.single[rfin]
passkeys = set((tuple(int(x) for x in dd), int(o)) for (dd, o), p in J.A.dec['Z'].mech)
fp = np.array([f for (_, f, _) in single], np.int64)
lab = np.array([l for (_, _, l) in single], np.int64)
w = np.array([sd.w[j] for (j, _, _) in single]); pr = 1 / (1 + np.exp(w))
org = np.array(['P' if (tuple(int(x) for x in J.hg['Z'].mech[j][0][0]), int(J.hg['Z'].mech[j][0][1])) in passkeys
                else 'H' for (j, _, _) in single])
bit_of_row = {int(row): b for b, row in enumerate(sd.rows_of[rfin])}
HX = np.array(J.H.HX, dtype=np.uint8)
cols = {}
for qd in range(HX.shape[1]):
    f = 0
    for a in np.flatnonzero(HX[:, qd]):
        f |= 1 << bit_of_row[int(fr[a])]
    cols[f] = qd
S = np.asarray(sd.S[rfin]); nlab = sd.nlab
def pred(f):
    return int(S[f * nlab + 1] > S[f * nlab + 0])
colpred = {f: pred(f) for f in cols}
n = len(single)
print('setup %.0fs; final Z slice: %d mechanisms (%d pass, %d hand-off); footprint bits %d; columns %d' % (
    time.time() - t0, n, (org == 'P').sum(), (org == 'H').sum(), len(sd.rows_of[rfin]), len(cols)), flush=True)
print('  singles: p range %.2e..%.2e (pass-labelled), hand-off p range %.2e..%.2e' % (
    pr[org == 'P'].min(), pr[org == 'P'].max(), pr[org == 'H'].min(), pr[org == 'H'].max()), flush=True)
# combinations by footprint, built incrementally (sets of size k as dict footprint -> list of (members, label, prob))
NB = len(sd.rows_of[rfin])
res = dict(strict={}, z1={})
# k = 1, 2 explicit; larger k by meet in the middle on pair / triple dictionaries
idx = np.arange(n)
pairs = collections.defaultdict(list)
for a in range(n):
    for b in range(a + 1, n):
        pairs[int(fp[a] ^ fp[b])].append((a, b, int(lab[a] ^ lab[b]), pr[a] * pr[b]))
singles_by = collections.defaultdict(list)
for a in range(n):
    singles_by[int(fp[a])].append((a, int(lab[a]), pr[a]))
def account(kind, k, members, l, p, target=0):
    d = res[kind].setdefault(k, dict(n=0, p=0.0, origins=collections.Counter(), cols=collections.Counter()))
    d['n'] += 1; d['p'] += p
    d['origins'][''.join(sorted(org[list(members)]))] += 1
    if kind == 'z1':
        d['cols'][int(cols[target])] += p
# strict k=1,2
for a, l, p in singles_by.get(0, []):
    if l == 1: account('strict', 1, (a,), l, p)
for (a, b, l, p) in pairs.get(0, []):
    if l == 1: account('strict', 2, (a, b), l, p)
# z1 k=1,2
for f, qd in cols.items():
    for a, l, p in singles_by.get(f, []):
        if l != colpred[f]: account('z1', 1, (a,), l, p, f)
    for (a, b, l, p) in pairs.get(f, []):
        if l != colpred[f]: account('z1', 2, (a, b), l, p, f)
# k = 3: single + pair
seen3 = set()
for c in range(n):
    for target, kind in [(0, 'strict')] + [(f, 'z1') for f in cols]:
        for (a, b, l, p) in pairs.get(int(fp[c]) ^ target, []):
            if c in (a, b):
                continue
            t = tuple(sorted((a, b, c)))
            if (t, target) in seen3:
                continue
            seen3.add((t, target))
            L = l ^ int(lab[c])
            if (kind == 'strict' and L == 1) or (kind == 'z1' and L != colpred[target]):
                account(kind, 3, t, L, p * pr[c], target)
print('k<=3 done %.0fs' % (time.time() - t0), flush=True)
# k = 4: pair + pair
keys = list(pairs.keys())
seen4 = set()
for k2 in keys:
    for target, kind in [(0, 'strict')] + ([(f, 'z1') for f in cols] if kZ >= 4 else []):
        other = pairs.get(k2 ^ target)
        if not other:
            continue
        for (a, b, l1, p1) in pairs[k2]:
            for (c, d, l2, p2) in other:
                if len({a, b, c, d}) < 4:
                    continue
                t = tuple(sorted((a, b, c, d)))
                if (t, target) in seen4:
                    continue
                seen4.add((t, target))
                L = l1 ^ l2
                if (kind == 'strict' and L == 1) or (kind == 'z1' and L != colpred[target]):
                    account(kind, 4, t, L, p1 * p2, target)
print('k=4 done %.0fs' % (time.time() - t0), flush=True)
# k = 5 strict: triple + pair with zero footprint
if kS >= 5:
    seen5 = set()
    for a in range(n):
        for b in range(a + 1, n):
            for c in range(b + 1, n):
                f3 = int(fp[a] ^ fp[b] ^ fp[c])
                for (x, y, l2, p2) in pairs.get(f3, []):
                    if len({a, b, c, x, y}) < 5:
                        continue
                    t = tuple(sorted((a, b, c, x, y)))
                    if t in seen5:
                        continue
                    seen5.add(t)
                    L = int(lab[a] ^ lab[b] ^ lab[c]) ^ l2
                    if L == 1:
                        account('strict', 5, t, L, pr[a] * pr[b] * pr[c] * p2)
    print('k=5 done %.0fs' % (time.time() - t0), flush=True)
for kind in ('strict', 'z1'):
    for k in sorted(res[kind]):
        d = res[kind][k]
        print('%-6s k=%d: %d sets, sum of prod p %.3g; origins %s' % (kind, k, d['n'], d['p'], dict(d['origins'].most_common(6))))
        if kind == 'z1':
            print('       columns involved %d: %s' % (len(d['cols']), sorted(d['cols'])))
    tot = sum(d['p'] for d in res[kind].values())
    print('%-6s total %.3g; smallest k %s' % (kind, tot, min(res[kind]) if res[kind] else None), flush=True)
json.dump({kind: {str(k): dict(n=d['n'], p=d['p'], origins=dict(d['origins']), cols={str(c): x for c, x in d['cols'].items()}) for k, d in v.items()} for kind, v in res.items()},
          open(os.path.join(os.path.dirname(circ.rstrip('/')), 'zslice_%s.json' % os.path.basename(pir)[:-4]), 'w'), indent=1)
bad_cols = set()
for k, d in res['z1'].items():
    bad_cols |= set(d['cols'])
safe = [qd for f, qd in cols.items() if qd not in bad_cols]
print('Z1 columns without a failing set of <= %d faults: %d of %d: %s' % (kZ, len(safe), len(cols), sorted(safe)))
print('time %.0fs' % (time.time() - t0))
