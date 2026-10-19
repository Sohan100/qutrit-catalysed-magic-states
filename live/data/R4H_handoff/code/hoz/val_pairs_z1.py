"""Pair test of the single-column Z rule with the full joint decoder (agent B_handoff2): every pair of 'late' Z-sector
mechanisms (touching the last noisy X round or the final slice, pass or hand-off) whose final-slice footprint is zero or
one column of H_X (the rule accepts it) is decoded by the joint Z decoder and must give its observable; pairs that
flip a post-selected pass detector are rejected by the pass.  Single late mechanisms likewise.
    python3 val_pairs_z1.py <pir> <q> [W]"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import numpy as np
import hsim, jointdec
pir = sys.argv[1]; q = float(sys.argv[2]); Wcut = float(sys.argv[3]) if len(sys.argv) > 3 else 20.0
base = os.path.dirname(HERE)
t0 = time.time()
H = hsim.Handoff(pir, os.path.join(base, 'circ'), verbose=False)
J = jointdec.JointModel(pir, H, q, os.path.join(base, 'tables'), verbose=False)
hg = J.hg['Z']; nd = hg.nd
dr = np.array(J.dround['Z']); fr = J.base['Z']['finrows']
rfin = int(dr[fr[0]])
HX = np.array(J.H.HX, dtype=np.uint8)
colset = set()
for qd in range(HX.shape[1]):
    v = np.zeros(nd, np.uint8); v[fr[np.flatnonzero(HX[:, qd])]] = 1
    colset.add(v[fr].tobytes())
zero = np.zeros(len(fr), np.uint8).tobytes()
pid = J.base['Z']['pir_ids']
psrow = np.array([pid[i] >= 0 and 'PS' in J.A.tags[int(pid[i])] for i in range(len(pid))] + [False] * (nd - len(pid)))
rows = [np.array(dd, np.int64) for (dd, o), p in hg.mech]
obs = np.array([o for (dd, o), p in hg.mech], np.uint8)
late = [j for j in range(len(rows)) if len(rows[j]) and dr[rows[j]].max() >= rfin - 1 and not psrow[rows[j]].any()]
print('late Z mechanisms %d of %d' % (len(late), len(rows)), flush=True)
cand = []
for i, j in enumerate(late):
    cand.append((j, -1))
    for k in late[i + 1:]:
        cand.append((j, k))
syn = np.zeros((len(cand), nd), np.uint8)
for t, (j, k) in enumerate(cand):
    syn[t, rows[j]] ^= 1
    if k >= 0:
        syn[t, rows[k]] ^= 1
fin = syn[:, fr]
touchfin = np.array([dr[rows[j]].max() >= rfin or (k >= 0 and dr[rows[k]].max() >= rfin) for (j, k) in cand])
acc = np.array([fin[t].tobytes() in colset or fin[t].tobytes() == zero for t in range(len(cand))]) & touchfin
idx = np.flatnonzero(acc)
truth = np.array([obs[j] ^ (obs[k] if k >= 0 else 0) for (j, k) in cand], np.uint8)
print('candidates %d (singles %d), with a member at the final slice and accepted by the rule %d; decoding' % (len(cand), len(late), len(idx)), flush=True)
pred, pw, W, Z = J.decode(syn[idx], 'Z', skip_w=40.0)
heavy = W.min(axis=1) > Wcut
fail = (pred != truth[idx]) & ~heavy
print('decoded %d: heavy %d, FAILED %d (%.0fs)' % (len(idx), int(heavy.sum()), int(fail.sum()), time.time() - t0), flush=True)
for t in np.flatnonzero(fail)[:8]:
    j, k = cand[idx[t]]
    print('   failing: rows %s o%d + rows %s o%d, pw %.3g' % (list(rows[j]), obs[j], list(rows[k]) if k >= 0 else '-', obs[k] if k >= 0 else -1, pw[t]))
