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
sp = json.load(open(sys.argv[6]))
kidx = {(tuple(int(x) for x in dd), int(oo)): j for j, ((dd, oo), p) in enumerate(hg.mech)}
targets = []
for (r1, o1), (r2, o2) in sp['safe_keys']:
    targets.append((kidx[(tuple(r1), int(o1))], kidx[(tuple(r2), int(o2))]))
if len(sys.argv) > 7:
    lo_, hi_ = (int(x) for x in sys.argv[7].split(':'))
    targets = targets[lo_:hi_]
unsafe = {}
for ti, (m1, m2) in enumerate(targets):
    km = K[m1] ^ K[m2]; lm = int(lab[m1] ^ lab[m2]); em = exact_key([m1, m2])
    excl = {m1, m2}
    found = []
    for s in np.flatnonzero(K == km):
        if s not in excl and int(lab[s]) != lm and exact_key([s])[:2] == em[:2]:
            found.append((int(s),))
    lo = np.searchsorted(PKs, km, 'left'); hi = np.searchsorted(PKs, km, 'right')
    for y in o[lo:hi]:
        S = (int(iu[y]), int(ju[y]))
        if set(S) & excl: continue
        ek = exact_key(S)
        if ek[:2] == em[:2] and ek[2] != lm:
            found.append(S)
    t3 = km ^ K
    lo = np.searchsorted(PKs, t3, 'left'); hi = np.searchsorted(PKs, t3, 'right')
    for s in np.flatnonzero(hi > lo):
        if s in excl or found: continue
        for y in o[lo[s]:hi[s]]:
            S = (int(s), int(iu[y]), int(ju[y]))
            if len(set(S)) < 3 or set(S) & excl: continue
            ek = exact_key(S)
            if ek[:2] == em[:2] and ek[2] != lm:
                found.append(tuple(sorted(S))); break
    if not found:
        t4 = km ^ PK
        lo = np.searchsorted(PKs, t4, 'left'); hi = np.searchsorted(PKs, t4, 'right')
        for x in np.flatnonzero(hi > lo):
            a_, b_ = int(iu[x]), int(ju[x])
            if a_ in excl or b_ in excl: continue
            for y in o[lo[x]:hi[x]]:
                c_, d_ = int(iu[y]), int(ju[y])
                S = (a_, b_, c_, d_)
                if len(set(S)) < 4 or set(S) & excl: continue
                ek = exact_key(S)
                if ek[:2] == em[:2] and ek[2] != lm:
                    found.append(tuple(sorted(S))); break
            if found: break
    if found:
        unsafe[(int(m1), int(m2))] = found[:2]
    if ti % 500 == 0:
        print('  %d of %d pairs, unsafe so far %d, %.0fs' % (ti, len(targets), len(unsafe), time.time() - t0), flush=True)
mech = hg.mech
safe_keys = [[[list(map(int, mech[a][0][0])), int(mech[a][0][1])], [list(map(int, mech[b][0][0])), int(mech[b][0][1])]]
             for a, b in targets if (int(a), int(b)) not in unsafe]
print('safe final-slice pairs checked against the whole model: %d, unsafe %d; %.0fs' % (len(targets), len(unsafe), time.time() - t0))
for (a, b), S in list(unsafe.items())[:5]:
    print('  unsafe pair', sorted(rows[a]), sorted(rows[b]), 'alt', [[sorted(rows[j]) for j in s] for s in S[:1]])
json.dump(dict(pir=os.path.basename(pir), n_checked=len(targets), n_unsafe=len(unsafe), safe_keys=safe_keys), open(outp, 'w'))
print('time %.0fs' % (time.time() - t0))
