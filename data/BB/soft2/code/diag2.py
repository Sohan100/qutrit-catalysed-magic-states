import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
tag = sys.argv[1]; name = sys.argv[2]
b = np.load('%s/%s.base.npz' % (OUT, tag))
z = np.load('%s/%s.dec_%s.npz' % (OUT, tag, name))
rows = [json.loads(l) for l in open('%s/%s.jsonl' % (OUT, tag))]
rows = [d for d in rows if d.get('st') in ('accepted', 'completed') and 'fin' in d]
nf = np.array([rows[i].get('nf', -1) for i in b['idx']])
F = z['F']; bad = 1 - F > 1e-6
est = est_of(name, z['gX'], z['gZ'])
o = np.argsort(est, kind='stable')
print('nf among OK shots: mean %.2f, quantiles' % nf.mean(), np.percentile(nf, [10, 50, 90, 99]))
print('nf of failures: mean %.2f' % nf[bad].mean(), np.percentile(nf[bad], [10, 50, 90]))
k = 0
for r, i in enumerate(o):
    if bad[i]:
        print('rank %d est %.1e nf %d wX %s wZ %s F %.2f' % (r, est[i], nf[i], np.round(z['wX'][i], 1), np.round(z['wZ'][i], 1), F[i]))
        k += 1
        if k >= 8: break
for n0 in range(0, 16):
    m = nf == n0
    if m.sum():
        print('nf=%d: %d shots, fail %.4f' % (n0, m.sum(), bad[m].mean()))
# Sigma p per sector
P = Pass(pir_path('s2k', tag.split('.')[1], float('.'.join(tag.split('.')[2:4]))), q_for(float('.'.join(tag.split('.')[2:4]))))
for s in 'XZ':
    print(s, 'sum of priors %.3f, min weight %.2f nats' % (P.prob[s]['p'].sum(), P.prob[s]['w'].min()))
