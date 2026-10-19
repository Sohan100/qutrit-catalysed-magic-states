"""Full-model check of the single-mechanism rule (agent R4H): for every mechanism m of the joint Z model that touches
the final slice, is there a set S of <= 4 other mechanisms of the whole model (pass bulk, last pass round, final slice)
with the same syndrome on all rows and the same gauge flips but another xi label?  If not, m is 'safe': a decoder
that explains a shot by m (plus faults away from the final slice) fails only on >= 5 faults.  Linear 64-bit hashing of
the (rows, gauge) syndromes with exact verification of every hash match.
    python3 full_safe.py <pir> <q> <tables_dir> <circ_dir> <out.json>"""
import os, sys, time, json
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.environ.setdefault('JOINT_SECTORS', 'Z')
import numpy as np
import hsim, jointdec
pir, q, tdir, circ, outp = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
t0 = time.time()
H = hsim.Handoff(pir, circ, verbose=False)
J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
hg = J.hg['Z']; nd = hg.nd; M = hg.ne
rng = np.random.default_rng(12345)
R = rng.integers(1, 2 ** 63 - 1, size=nd + 5, dtype=np.int64).astype(np.uint64)
K = np.zeros(M, np.uint64); lab = np.zeros(M, np.int64); rows = []
pid = J.base['Z']['pir_ids']
psrow = np.array([pid[i] >= 0 and 'PS' in J.A.tags[int(pid[i])] for i in range(len(pid))] + [False] * (nd - len(pid)))
if hg.lam_row is not None:
    psrow[hg.lam_row] = True
rej = np.zeros(M, bool)
for j, ((dd, o), p) in enumerate(hg.mech):
    k = np.uint64(0)
    for x in dd:
        k ^= R[x]
    g = int(J.Lg[j])
    for b in range(5):
        if (g >> b) & 1:
            k ^= R[nd + b]
    K[j] = k; lab[j] = o; rows.append(set(int(x) for x in dd))
    rej[j] = bool(psrow[list(dd)].any()) if len(dd) else False


def exact_key(S):
    r = set(); g = 0; l = 0
    for j in S:
        r ^= rows[j]; g ^= int(J.Lg[j]); l ^= int(lab[j])
    return frozenset(r), g, l


# pair table (all mechanisms)
iu, ju = np.triu_indices(M, 1)
PK = K[iu] ^ K[ju]
o = np.argsort(PK, kind='stable'); PKs = PK[o]
print('setup %.0fs; mechanisms %d, pairs %d' % (time.time() - t0, M, len(PK)), flush=True)
targets = np.flatnonzero(J.fin_touch)
unsafe = {}
for m in targets:
    km = K[m]; lm = int(lab[m]); em = exact_key([m])
    found = []
    # size 1
    for s in np.flatnonzero(K == km):
        if s != m and int(lab[s]) != lm and exact_key([s])[:2] == em[:2]:
            found.append((int(s),))
    # size 2: pairs with key km
    lo = np.searchsorted(PKs, km, 'left'); hi = np.searchsorted(PKs, km, 'right')
    for y in o[lo:hi]:
        S = (int(iu[y]), int(ju[y]))
        if m in S: continue
        ek = exact_key(S)
        if ek[:2] == em[:2] and ek[2] != lm:
            found.append(S)
    # size 3: single s + pair with key km ^ K[s]
    t3 = km ^ K
    lo = np.searchsorted(PKs, t3, 'left'); hi = np.searchsorted(PKs, t3, 'right')
    for s in np.flatnonzero(hi > lo):
        if s == m: continue
        for y in o[lo[s]:hi[s]]:
            S = (int(s), int(iu[y]), int(ju[y]))
            if len(set(S)) < 3 or m in S: continue
            ek = exact_key(S)
            if ek[:2] == em[:2] and ek[2] != lm:
                found.append(tuple(sorted(S)))
        if len(found) > 50: break
    # size 4: pair + pair
    if len(found) <= 50:
        t4 = km ^ PK
        lo = np.searchsorted(PKs, t4, 'left'); hi = np.searchsorted(PKs, t4, 'right')
        for x in np.flatnonzero(hi > lo):
            a_, b_ = int(iu[x]), int(ju[x])
            if m in (a_, b_): continue
            for y in o[lo[x]:hi[x]]:
                c_, d_ = int(iu[y]), int(ju[y])
                S = (a_, b_, c_, d_)
                if len(set(S)) < 4 or m in S: continue
                ek = exact_key(S)
                if ek[:2] == em[:2] and ek[2] != lm:
                    found.append(tuple(sorted(S)))
            if len(found) > 50: break
    if found:
        unsafe[int(m)] = sorted(set(found))[:5]
nsafe_single = int(sum(1 for m in targets if J.fin_single[m] and int(m) not in unsafe))
nsafe_two = int(sum(1 for m in targets if not J.fin_single[m] and int(m) not in unsafe))
print('final-touching mechanisms %d (single-slice %d, two-slice %d); unsafe: single-slice %d, two-slice %d; %.0fs' % (
    len(targets), int(J.fin_single.sum()), len(targets) - int(J.fin_single.sum()),
    int(J.fin_single.sum()) - nsafe_single, len(targets) - int(J.fin_single.sum()) - nsafe_two, time.time() - t0))
for m, S in list(unsafe.items())[:8]:
    print('  unsafe m %d rows %s o%d g%d single %s: e.g. %s' % (m, sorted(rows[m]), lab[m], J.Lg[m], bool(J.fin_single[m]),
                                                                [[(sorted(rows[j]), int(lab[j]), int(J.Lg[j])) for j in s] for s in S[:1]]))
mech = hg.mech
safe_keys = [[list(map(int, mech[m][0][0])), int(mech[m][0][1])] for m in targets if int(m) not in unsafe]
json.dump(dict(pir=os.path.basename(pir), n_targets=len(targets), unsafe={str(k): v for k, v in unsafe.items()},
               safe_keys=safe_keys), open(outp, 'w'))
print('time %.0fs' % (time.time() - t0))
