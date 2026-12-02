"""Check 4 (empirical part): run fault pairs that the exact agent's reduction discarded through the production engine
and decoder, looking for one that is accepted and fails.

The discarded set is read from their files only as labels: Q-touching faults (qtype != 'free' in c3.cands3.json) and
the kept engine pairs (c4.cands4.json). A pair of two Q-touching faults at distinct locations that is not in c4 was
dropped by rule W (survivor filter), W', C or A. We sample such pairs with probability proportional to the rate
product (all of them, and separately pairs whose ticks are within `span`), run each `per` times on our zero-rate copy
(forcemulti, abort=1) and decode with vrun.Dec.

    python3 rules_test.py <npairs> <per> <span> <seed>
"""
import glob
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vrun  # noqa: E402

npairs, per, span, seed = int(sys.argv[1]), int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
X = vrun.BASE + '/studies/LADDER/exact/runs/o7c33_SD6'
design = 'o7c33'
src = vrun.pir_path(design)
idx = json.load(open(X + '/singles.idx.json'))
qtype = json.load(open(X + '/c3.cands3.json'))['qtype']
kept = json.load(open(X + '/c4.cands4.json'))['pairs']
n = len(idx)
keys = np.array(sorted(min(a, b) * n + max(a, b) for a, b in kept), dtype=np.int64)
del kept
Q = np.array([j for j in range(n) if qtype[j] != 'free'])
r = np.array([idx[j][5] for j in Q])
loc = np.array([idx[j][0] for j in Q])
tick = np.array([idx[j][7] for j in Q])
p = 1e-3
print('Q-touching faults', len(Q), 'sum r/p', r.sum() / p)
rng = np.random.default_rng(seed)
pr = r / r.sum()


def sample(m, close):
    out = []
    tries = 0
    while len(out) < m:
        a, b = rng.choice(len(Q), size=2, p=pr)
        tries += 1
        if loc[a] == loc[b]:
            continue
        if close and abs(tick[a] - tick[b]) > span:
            continue
        ja, jb = int(Q[a]), int(Q[b])
        k = min(ja, jb) * n + max(ja, jb)
        i = np.searchsorted(keys, k)
        out.append((ja, jb, bool(i < len(keys) and keys[i] == k)))
    return out, tries


def fline(j):
    e = idx[j]
    m = 4 if e[6] in ('QDEP2', 'TDEP2', 'HDEP2') else 2
    return '@%d %s' % (e[0], ' '.join(str(x) for x in e[1:1 + m]))


fit = sorted(glob.glob('%s/studies/LADDER/out/%s_SD6_0.001/*.jsonl.gz' % (vrun.BASE, design)))[0]
D = vrun.Dec(src, vrun.QPRIOR['SD6'], fit, '%s/runs/f1_%s.json' % (vrun.VER, design))
res = dict(npairs=npairs, per=per, span=span, seed=seed, n_qtouch=len(Q), sum_r_over_p=float(r.sum() / p))
for lab, close in (('all', False), ('close', True)):
    pairs, tries = sample(npairs, close)
    disc = [(a, b) for a, b, k in pairs if not k]
    frac_disc = len(disc) / len(pairs)
    # rate weight of the sampled population (ordered draws of distinct locations, divided by 2 for unordered pairs)
    W = (r.sum() ** 2) / 2 / p ** 2 * (len(pairs) / tries)
    lists = [[fline(a), fline(b)] for a, b in disc]
    tag = 'rules_%s_s%d' % (lab, seed)
    shots = vrun.run_multi(src, lists, per, seed + (0 if lab == 'all' else 1), tag)
    d = D.decode(shots)
    lid = d['s'] // per
    fail = d['ok'] & (1 - d['F'] > 1e-6)
    acc_sets = sorted(set(lid[d['ok']].tolist()))
    fail_sets = sorted(set(lid[fail].tolist()))
    nshot = len(disc) * per
    # A of the discarded part of this population: W * frac_disc * mean acceptance-and-failure (Poisson 95% if none)
    A_up = W * frac_disc * (max(fail.sum(), 3.0) / nshot)
    res[lab] = dict(sampled=len(pairs), discarded=len(disc), frac_discarded=frac_disc, W_pop_over_p2=W,
                    shots=nshot, accepted_shots=int(d['ok'].sum()), accepted_sets=len(acc_sets),
                    failing_shots=int(fail.sum()), failing_sets=[[idx[disc[i][0]], idx[disc[i][1]]] for i in fail_sets],
                    A_discarded_est_or_95up=A_up,
                    accepted_examples=[[idx[disc[i][0]], idx[disc[i][1]]] for i in acc_sets[:20]])
    print(lab, json.dumps({k: v for k, v in res[lab].items() if k not in ('accepted_examples',)})[:1500], flush=True)
    os.remove(shots)
json.dump(res, open('%s/runs/rules_test_s%d.json' % (vrun.VER, seed), 'w'), indent=1)
