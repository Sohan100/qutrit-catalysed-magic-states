"""Safe final-slice pairs for the gauge rule (agent R4H).  A pair {a, b} of single-slice final mechanisms is safe if
no set of <= 4 final-slice mechanisms has the same extended footprint (D'_X bits, gauge bits) and a different xi label.
Then the decoder's pair explanation fails only on >= 5 faults.  Writes <out.json>: list of safe pairs as mechanism
keys (rows, obs) plus the probability mass of safe and unsafe pairs.
    python3 safe_pairs.py <pir> <q> <tables_dir> <circ_dir> <out.json>"""
import os, sys, time, collections, json, itertools
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
os.environ.setdefault('JOINT_SECTORS', 'Z')
import numpy as np
import hsim, jointdec
pir, q, tdir, circ, outp = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
t0 = time.time()
H = hsim.Handoff(pir, circ, verbose=False)
J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
sd = J.sd['Z']
dr = np.array(J.dround['Z']); fr = J.base['Z']['finrows']
rfin = int(dr[fr[0]])
single = sd.single[rfin]
NB = len(sd.rows_of[rfin])
idx = np.array([j for (j, _, _) in single], np.int64)
fp = np.array([f for (_, f, _) in single], np.int64)
lab = np.array([l for (_, _, l) in single], np.int64)
key = fp | (J.Lg[idx] << NB)
pr = J.hg['Z'].p[idx]
n = len(idx)
# labels reachable by sets of size 1..4 per extended footprint
reach = collections.defaultdict(set)      # key -> set of labels of <= 4-sets
by1 = collections.defaultdict(set)
for a in range(n):
    reach[int(key[a])].add(int(lab[a]))
pairs = collections.defaultdict(list)
for a, b in itertools.combinations(range(n), 2):
    pairs[int(key[a] ^ key[b])].append((a, b))
    reach[int(key[a] ^ key[b])].add(int(lab[a] ^ lab[b]))
for c in range(n):
    for k2, lst in pairs.items():
        pass
# triples and quads by meet in the middle only for the footprints of pairs (the targets)
targets = set(pairs.keys())
trip_lab = collections.defaultdict(set)
for c in range(n):
    kc = int(key[c])
    for t in targets:
        for (a, b) in pairs.get(kc ^ t, ()):
            if c != a and c != b:
                trip_lab[t].add(int(lab[a] ^ lab[b] ^ lab[c]))
print('triples done %.0fs' % (time.time() - t0), flush=True)
quad_lab = collections.defaultdict(set)
for t in targets:
    for k2, lst in pairs.items():
        other = pairs.get(k2 ^ t)
        if not other:
            continue
        labs1 = set(int(lab[a] ^ lab[b]) for (a, b) in lst)
        # disjointness matters only when a label would be added; check explicitly for small lists
        for (a, b) in lst:
            for (c, d) in other:
                if len({a, b, c, d}) == 4:
                    quad_lab[t].add(int(lab[a] ^ lab[b] ^ lab[c] ^ lab[d]))
                    if len(quad_lab[t]) == 2:
                        break
            if len(quad_lab[t]) == 2:
                break
print('quads done %.0fs' % (time.time() - t0), flush=True)
safe = []; p_safe = 0.0; p_unsafe = 0.0; n_unsafe = 0
for t, lst in pairs.items():
    labs = set(reach.get(t, set())) | trip_lab.get(t, set()) | quad_lab.get(t, set())
    for (a, b) in lst:
        pp = pr[a] * pr[b]
        if labs == {int(lab[a] ^ lab[b])} and t != 0:
            safe.append([int(idx[a]), int(idx[b])]); p_safe += pp
        else:
            n_unsafe += 1; p_unsafe += pp
mech = J.hg['Z'].mech
out = dict(pir=os.path.basename(pir), n_single=n, n_pairs=int(n * (n - 1) // 2), n_safe=len(safe), n_unsafe=n_unsafe,
           p_safe=p_safe, p_unsafe=p_unsafe,
           safe_keys=[[[list(map(int, mech[a][0][0])), int(mech[a][0][1])], [list(map(int, mech[b][0][0])), int(mech[b][0][1])]]
                      for a, b in safe])
json.dump(out, open(outp, 'w'))
print('pairs %d: safe %d (prob mass %.3g), unsafe %d (%.3g); %.0fs' % (out['n_pairs'], len(safe), p_safe, n_unsafe,
                                                                       p_unsafe, time.time() - t0))
