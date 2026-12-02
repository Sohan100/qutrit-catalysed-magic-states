"""route of every failing pair found by strat k=2: Q-free member (python lemma), engine set, or pruned (must not be)"""
import json, sys, collections
strat, idxp, c4p, sigp = sys.argv[1:5]
S = json.load(open(strat))
idx = json.load(open(idxp))
key = {(e[0], tuple(e[1:5])): j for j, e in enumerate(idx)}
sig = {e['j']: e['kind'] for e in json.load(open(sigp))}
eng = set(tuple(p) for p in json.load(open(c4p))['pairs'])
cnt = collections.Counter()
ex = []
for f in S['fail_list']:
    js = []
    for l in f['fl']:
        js.append(key.get((l[0], tuple(l[1:5]))))
    if None in js or len(js) != 2:
        cnt['unmatched'] += 1
        continue
    a, b = sorted(js, key=lambda j: (idx[j][0], j))
    qa, qb = sig[a] != 'free', sig[b] != 'free'
    if not (qa and qb):
        r = 'python (Q-free member)'
    elif (a, b) in eng or (b, a) in eng:
        r = 'engine set'
    else:
        r = 'PRUNED (check)'
        ex.append([a, b, f['F'], f['g']])
    cnt[r] += 1
print(dict(cnt))
print('pruned examples', ex[:10])
