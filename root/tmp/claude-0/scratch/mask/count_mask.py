# count shots that pass every check except lambda (zero final X syndrome, TL2, no PS detector) in a filtered shots file
import sys, json, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.soft import SoftAnalyzer
pir, shots = sys.argv[1], sys.argv[2]
A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='match', tref='g1', lam_soft=1e-6)
rows = [json.loads(l) for l in open(shots)]
rows = [d for d in rows if d.get('st') in ('accepted', 'completed') and 'fin' in d]
S = len(rows)
D = np.zeros((S, A.ndet), dtype=np.uint8)
for i, d in enumerate(rows):
    for j in d.get('det', []): D[i, j] = 1
lam, syn0 = A.catfinal.decode([d['fin'] for d in rows], correct=False)
ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
tl2 = A.cser.accept_matrix2(D)
nops = ~(D[:, ps].any(axis=1))
rest = syn0 & tl2 & nops
print('rows %d: syn0 %d, tl2 %d, noPS %d, rest OK %d; lam among rest OK: %s' % (S, syn0.sum(), tl2.sum(), nops.sum(), rest.sum(), dict(zip(*np.unique(lam[rest], return_counts=True)))))
sel = np.flatnonzero(rest & (lam != 1))
out = sys.argv[3] if len(sys.argv) > 3 else None
if out:
    with open(out, 'w') as f:
        for i in sel: f.write(json.dumps(rows[i]) + '\n')
    print('wrote', len(sel), 'rows to', out)
