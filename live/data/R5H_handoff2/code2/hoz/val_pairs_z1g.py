"""Pair test of Z1G and Z2G (agent R4H), after val_pairs_z1.py (agent B): every pair of 'late' Z-sector mechanisms
of the joint model (touching the last noisy X round of the pass or the final slice, pass or hand-off, not flipping a
post-selected pass detector or lambda) and every single late mechanism, with the gauge label of the pair, is decoded
by the joint Z decoder with x0; a pair accepted by the rule must give its observable.  Pairs whose members do not
touch the final slice are left to the pass (their syndrome has no final-slice part).
    python3 val_pairs_z1g.py <pir> <q> <tables_dir> <circ_dir> [safe_pairs.json] [W] [--limit N]"""
import os, sys, time, collections
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.environ.setdefault('JOINT_SECTORS', 'Z')
import numpy as np
import hsim, jointdec, gauge_rule
from val_single_z1g import safe_index, rules
a = sys.argv[1:]
pir, q, tdir, circ = a[0], float(a[1]), a[2], a[3]
spath = a[4] if len(a) > 4 and not a[4].startswith('--') else None
Wcut = float(a[5]) if len(a) > 5 and not a[5].startswith('--') else 20.0
limit = int(a[a.index('--limit') + 1]) if '--limit' in a else None
t0 = time.time()
H = hsim.Handoff(pir, circ, verbose=False)
J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
safe = safe_index(J, spath)
hg = J.hg['Z']; nd = hg.nd
dr = np.array(J.dround['Z']); fr = J.base['Z']['finrows']
rfin = int(dr[fr[0]])
pid = J.base['Z']['pir_ids']
psrow = np.array([pid[i] >= 0 and 'PS' in J.A.tags[int(pid[i])] for i in range(len(pid))] + [False] * (nd - len(pid)))
if hg.lam_row is not None:
    psrow[hg.lam_row] = True
rows = [np.array(dd, np.int64) for (dd, o), p in hg.mech]
obs = np.array([o for (dd, o), p in hg.mech], np.uint8)
late = [j for j in range(len(rows)) if len(rows[j]) and dr[rows[j]].max() >= rfin - 1 and not psrow[rows[j]].any()]
print('late Z mechanisms %d of %d; safe pairs %d' % (len(late), len(rows), len(safe)), flush=True)
cand = []
for i, j in enumerate(late):
    cand.append((j, -1))
    for k in late[i + 1:]:
        cand.append((j, k))
touchfin = np.array([dr[rows[j]].max() >= rfin or (k >= 0 and dr[rows[k]].max() >= rfin) for (j, k) in cand])
# near pairs: row sets intersect or are joined by one mechanism of the model; far pairs decode as the union of their
# members (checked on a random sample)
nbr = [set() for _ in range(nd)]
for jj, r in enumerate(rows):
    for x in r:
        nbr[x].add(jj)
reach = {}
for j in late:
    rr = set(int(x) for x in rows[j])
    ext = set(rr)
    for x in rr:
        for m in nbr[x]:
            ext |= set(int(y) for y in rows[m])
    reach[j] = (rr, ext)
near = np.array([k < 0 or bool(reach[j][1] & reach[k][0]) for (j, k) in cand])
if '--finpairs' in a:
    # both members touch the final slice (the pairs where hand-off faults meet), singles included
    near &= np.array([J.fin_touch[j] and (k < 0 or J.fin_touch[k]) for (j, k) in cand])
rng = np.random.default_rng(11)
far = np.flatnonzero(touchfin & ~near)
nfar = int(a[a.index('--far') + 1]) if '--far' in a else 3000
far = rng.choice(far, size=min(nfar, len(far)), replace=False) if len(far) else far
idx = np.concatenate([np.flatnonzero(touchfin & near), np.sort(far)])
print('touching the final slice %d: near %d, far %d (sampled %d)' % (int(touchfin.sum()), int((touchfin & near).sum()),
      int((touchfin & ~near).sum()), len(far)), flush=True)
if limit:
    idx = idx[:limit]
syn = np.zeros((len(idx), nd), np.uint8)
G = np.zeros(len(idx), np.int64); truth = np.zeros(len(idx), np.uint8)
for t, c in enumerate(idx):
    j, k = cand[c]
    syn[t, rows[j]] ^= 1; G[t] = J.Lg[j]; truth[t] = obs[j]
    if k >= 0:
        syn[t, rows[k]] ^= 1; G[t] ^= J.Lg[k]; truth[t] ^= obs[k]
# prefilter: a rule can accept a syndrome only if its final rows equal those of x0's final-touching part (the rest of
# x0 lies away from the final slice): zero, one final-touching mechanism (Z1G, Z1P) or a safe pair (Z2G)
fset = set([np.zeros(len(fr), np.uint8).tobytes()])
FR = np.zeros((hg.ne, len(fr)), np.uint8)
frpos = {int(x): i for i, x in enumerate(fr)}
for j, ((dd, oo), pp) in enumerate(hg.mech):
    for x in dd:
        if int(x) in frpos:
            FR[j, frpos[int(x)]] ^= 1
for j in np.flatnonzero(J.fin_touch):
    fset.add(FR[j].tobytes())
if '--noZ2' not in a:
    for (aa, bb) in safe:
        fset.add((FR[aa] ^ FR[bb]).tobytes())
keepc = np.array([(FR[cand[c][0]] ^ (FR[cand[c][1]] if cand[c][1] >= 0 else 0)).tobytes() in fset for c in idx])
print('prefilter: %d of %d candidates can be accepted by a rule' % (int(keepc.sum()), len(idx)), flush=True)
idx = idx[keepc]
syn = np.zeros((len(idx), nd), np.uint8)
G = np.zeros(len(idx), np.int64); truth = np.zeros(len(idx), np.uint8)
for t, c in enumerate(idx):
    j, k = cand[c]
    syn[t, rows[j]] ^= 1; G[t] = J.Lg[j]; truth[t] = obs[j]
    if k >= 0:
        syn[t, rows[k]] ^= 1; G[t] ^= J.Lg[k]; truth[t] ^= obs[k]
print('candidates %d (singles %d), selected %d; full decode in blocks' % (len(cand), len(late), len(idx)), flush=True)
W = np.zeros((len(idx), 2)); Z = np.zeros((len(idx), 2)); X0 = [None] * len(idx)
C0 = np.full(len(idx), -1, np.int64); W0 = np.zeros(len(idx))
for b0 in range(0, len(idx), 5000):
    b1 = min(len(idx), b0 + 5000)
    W[b0:b1], Z[b0:b1], X0[b0:b1], C0[b0:b1], W0[b0:b1] = gauge_rule.decode_x0(J, syn[b0:b1], 'Z', skip_w=40.0)
    print('  decoded %d of %d, %.0fs' % (b1, len(idx), time.time() - t0), flush=True)
pred, pw = gauge_rule.summarize(W, Z)
RU, gx0, nfin, single = rules(J, X0, C0, pred, W, G, safe, Wcut)
for name, acc in RU.items():
    fail = acc & (pred != truth)
    print('%s: decoded %d, accepted %d, FAILED %d (%.0fs)' % (name, len(idx), int(acc.sum()), int(fail.sum()),
                                                             time.time() - t0), flush=True)
    for t in np.flatnonzero(fail)[:8]:
        j, k = cand[idx[t]]
        print('   failing: rows %s o%d g%d + rows %s, pw %.3g nfin %d' % (list(rows[j]), obs[j], J.Lg[j],
                                                                       list(rows[k]) if k >= 0 else '-', pw[t], nfin[t]))
# reference: the plain Z1 rule (no gauge, D'_X zero or one column) on the same pairs
HX = np.array(H.HX, dtype=np.uint8)
colset = set()
for qd in range(HX.shape[1]):
    v = np.zeros(nd, np.uint8); v[fr[np.flatnonzero(HX[:, qd])]] = 1
    colset.add(v[fr].tobytes())
fin = syn[:, fr]
z1 = np.array([fin[t].tobytes() in colset or not fin[t].any() for t in range(len(idx))]) & (W.min(axis=1) <= Wcut)
print('Z1 (no gauge), among the risky pairs: accepted %d, FAILED %d' % (int(z1.sum()), int((z1 & (pred != truth)).sum())))
print('time %.0fs' % (time.time() - t0))
