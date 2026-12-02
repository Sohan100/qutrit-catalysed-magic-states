"""breakdown of the engine candidate pairs by Q type and acceptance alone, and by tick gap"""
import json, sys, collections
c = json.load(open(sys.argv[1]))
sig = json.load(open(sys.argv[2]))
acc = {e['j']: e['acc'] > 0 for e in sig}
tick = {e['j']: e['tick'] for e in sig}
qt = c['qtype']
cnt = collections.Counter()
gap = collections.Counter()
for j1, j2 in c['pairs']:
    k = tuple(sorted([(qt[j1], 'A' if acc[j1] else 'R'), (qt[j2], 'A' if acc[j2] else 'R')]))
    cnt[k] += 1
    gap[min(abs(tick[j2] - tick[j1]) // 10, 9)] += 1
for k, v in cnt.most_common():
    print(k, v)
print('tick gap /10:', sorted(gap.items()))
