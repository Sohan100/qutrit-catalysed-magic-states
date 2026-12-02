import sys, time, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/soft2/code')
from common import *
noise = sys.argv[1]; p = float(sys.argv[2]); seed = int(sys.argv[3])
t0 = time.time()
P = Pass(pir_path('s2k', noise, p), q_for(p))
print('build %.1fs' % (time.time() - t0))
for s in 'XZ':
    pr = P.prob[s]
    H = pr['H']
    print(s, 'nd', H.shape[0], 'ne', H.shape[1], 'L weight', int(pr['L'].sum()), 'col deg max', int(H.sum(axis=0).max()),
          'row deg max', int(H.sum(axis=1).max()), 'lam_row', P.A.dec[s].lam_row)
tag = chunk_tag('s2k', noise, p, seed)
t0 = time.time()
sh = P.load('%s/%s.jsonl' % (OUT, tag))
N = n_total(tag)
print('load %.1fs rows %d N %d' % (time.time() - t0, sh['D'].shape[0], N))
ok = sh['ok']
lam1 = sh['lam'] == 1
print('completed rows %d (%.4f of N); PS fired %d; lam!=1 %d; syn0 false %d; tl2 reject %d; ok %d (%.4f of N)' % (
    len(ok), len(ok) / N, sh['ps_fired'].sum(), (~lam1).sum(), (~sh['syn0']).sum(), (~sh['tl2']).sum(), ok.sum(), ok.sum() / N))
idx = np.flatnonzero(ok)
for s in 'XZ':
    syn = P.syndromes(s, sh['D'][idx])
    w = syn.sum(axis=1)
    print(s, 'syndrome weight among ok: mean %.2f, zero %.3f, quantiles' % (w.mean(), (w == 0).mean()), np.percentile(w, [50, 90, 99]))
