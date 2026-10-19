"""Full-model check of the K1 X rule (agent R5H), after full_safe.py (agent R4H) for the Z sector.

For every mechanism m of the joint X model that touches a cat residual row (kappa_j, a source X fault next to a CZ,
merged hand-off faults), is there a set S of <= 4 other mechanisms of the whole X model with the same syndrome on every
row but the other observable?  If not, m is 'safe': a decoder whose x0 holds m as its only residual-row mechanism
(plus faults away from the hand-off) fails only on >= 5 faults.  A target X fault next to a CZ_j that the target matching
labels in the other interval adds the kappa_j pattern with observable 0, which is the key of kappa_j itself, so the
search covers it.  Also reports the lightest undetectable logical made of residual-row mechanisms only (the cat chain).
Linear 64-bit hashing of the syndromes with exact verification of every hash match.
    python3 xsafe_k1.py <pir> <q> <tables_dir> <circ_dir> <out.json>          (HANDOFF_R sets r)"""
import os, sys, time, json, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.environ['JOINT_SECTORS'] = 'X'
import numpy as np
import hsim, jointdec, krule
pir, q, tdir, circ, outp = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
t0 = time.time()
H = hsim.Handoff(pir, circ, verbose=False)
J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
hg = J.hg['X']; nd = hg.nd; M = hg.ne
ctm = krule.cat_touch_mask(J)
rng = np.random.default_rng(12345)
R = rng.integers(1, 2 ** 63 - 1, size=nd, dtype=np.int64).astype(np.uint64)
K = np.zeros(M, np.uint64); lab = np.zeros(M, np.int64); rows = []
for j, ((dd, o), p) in enumerate(hg.mech):
    k = np.uint64(0)
    for x in dd:
        k ^= R[x]
    K[j] = k; lab[j] = o; rows.append(frozenset(int(x) for x in dd))


def exact(S):
    r = set(); l = 0
    for j in S:
        r ^= rows[j]; l ^= int(lab[j])
    return frozenset(r), l


iu, ju = np.triu_indices(M, 1)
PK = K[iu] ^ K[ju]
o = np.argsort(PK, kind='stable'); PKs = PK[o]
print('setup %.0fs; r = %d; X mechanisms %d, residual-row mechanisms %d, pairs %d' % (
    time.time() - t0, H.r, M, int(ctm.sum()), len(PK)), flush=True)
targets = np.flatnonzero(ctm)
unsafe = {}
minsize = {}
for m in targets:
    km = K[m]; lm = int(lab[m]); em = exact([m])[0]
    found = []
    for s in np.flatnonzero(K == km):
        if s != m and int(lab[s]) != lm and exact([s])[0] == em:
            found.append((int(s),))
    lo = np.searchsorted(PKs, km, 'left'); hi = np.searchsorted(PKs, km, 'right')
    for y in o[lo:hi]:
        S = (int(iu[y]), int(ju[y]))
        if m in S:
            continue
        r_, l_ = exact(S)
        if r_ == em and l_ != lm:
            found.append(S)
    if not found:
        t3 = km ^ K
        lo = np.searchsorted(PKs, t3, 'left'); hi = np.searchsorted(PKs, t3, 'right')
        for s in np.flatnonzero(hi > lo):
            if s == m:
                continue
            for y in o[lo[s]:hi[s]]:
                S = (int(s), int(iu[y]), int(ju[y]))
                if len(set(S)) < 3 or m in S:
                    continue
                r_, l_ = exact(S)
                if r_ == em and l_ != lm:
                    found.append(tuple(sorted(S)))
            if len(found) > 20:
                break
    if not found:
        t4 = km ^ PK
        lo = np.searchsorted(PKs, t4, 'left'); hi = np.searchsorted(PKs, t4, 'right')
        for x in np.flatnonzero(hi > lo):
            a_, b_ = int(iu[x]), int(ju[x])
            if m in (a_, b_):
                continue
            for y in o[lo[x]:hi[x]]:
                c_, d_ = int(iu[y]), int(ju[y])
                S = (a_, b_, c_, d_)
                if len(set(S)) < 4 or m in S:
                    continue
                r_, l_ = exact(S)
                if r_ == em and l_ != lm:
                    found.append(tuple(sorted(S)))
            if len(found) > 20:
                break
    if found:
        unsafe[int(m)] = sorted(set(found))[:5]
        minsize[int(m)] = min(len(f) for f in found)
print('residual-row mechanisms %d; unsafe %d; %.0fs' % (len(targets), len(unsafe), time.time() - t0), flush=True)
for m, S in list(unsafe.items())[:10]:
    print('  unsafe m %d rows %s o%d: alternative of size %d, e.g. %s' % (
        m, sorted(rows[m]), lab[m], minsize[m], [[(sorted(rows[j]), int(lab[j])) for j in s] for s in S[:1]]))
# the cat chain: lightest undetectable logical made of residual-row-only mechanisms (cat parity flips)
cr = set(int(x) for x in J.cat_rows)
conly = [j for j in targets if rows[j] and rows[j] <= cr]
best = None
for k in range(1, len(conly) + 1):
    for S in itertools.combinations(conly, k):
        r_, l_ = exact(S)
        if not r_ and l_:
            best = S
            break
    if best is not None or k >= 8:
        break
print('cat-row-only mechanisms %d; lightest undetectable logical among them: %s faults (%s)' % (
    len(conly), len(best) if best else '>8', [(sorted(rows[j]), int(lab[j]), round(float(hg.p[j]), 4)) for j in (best or [])]))
json.dump(dict(pir=os.path.basename(pir), r=H.r, n_targets=len(targets),
               unsafe={str(k): v for k, v in unsafe.items()}, minsize=minsize,
               cat_chain=len(best) if best else None), open(outp, 'w'))
print('time %.0fs' % (time.time() - t0))
