"""low-fault failures: decode with exact ILP and report"""
import sys, os, json, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
import decoders as DEC
tag = sys.argv[1]; name = sys.argv[2]; nfmax = int(sys.argv[3])
noise = tag.split('.')[1]; p = float('.'.join(tag.split('.')[2:4]))
b = np.load('%s/%s.base.npz' % (OUT, tag))
z = np.load('%s/%s.dec_%s.npz' % (OUT, tag, name))
rows = [json.loads(l) for l in open('%s/%s.jsonl' % (OUT, tag))]
rows = [d for d in rows if d.get('st') in ('accepted', 'completed') and 'fin' in d]
nf = np.array([rows[i].get('nf', -1) for i in b['idx']])
F = z['F']; bad = 1 - F > 1e-6
sel = np.flatnonzero(bad & (nf <= nfmax))
print('failures with nf <= %d: %d' % (nfmax, len(sel)))
P = Pass(pir_path('s2k', noise, p), q_for(p))
for s in 'XZ':
    dec = DEC.get('ilp')
    pred, gap = dec(P.dem_matrix(s), P.prob[s]['p'], b['s' + s][sel])
    zpred = z['pred' + s][sel]
    for j, i in enumerate(sel):
        print(s, 'shot', i, 'nf', nf[i], '|s|', b['s' + s][i].sum(), 'dec W', np.round(z['w' + s][i], 1), 'ilp W', np.round(dec.last_w[j], 1), 'dec pred', zpred[j], 'ilp pred', pred[j])
a = b['a0'][sel] ^ z['predX'][sel]; bb = b['b0'][sel] ^ z['predZ'][sel]
print('residual a (X err on output) per shot', a, 'b (Z err)', bb, 'F', np.round(F[sel], 3))
