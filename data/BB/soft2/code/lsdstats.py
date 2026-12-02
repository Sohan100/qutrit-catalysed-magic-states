import sys, os, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *
from ldpc import BpLsdDecoder
P = Pass(pir_path('s2k', 'SD6', 1e-3), q_for(1e-3))
z = np.load(OUT + '/s2k.SD6.0.001.s170001.base.npz')
H = P.prob['X']['H']
d = BpLsdDecoder(H.astype(np.uint8), error_channel=list(P.prob['X']['p']), max_iter=60, bp_method='minimum_sum', ms_scaling_factor=0.75, lsd_method='lsd_cs', lsd_order=0)
d.set_do_stats(True)
for i in range(5):
    s = z['sX'][i]
    e = d.decode(s)
    st = d.statistics
    print('syndrome weight', s.sum(), 'converged', d.converge, 'iter', d.iter)
    for k, v in st.items():
        if k == 'individual_cluster_stats':
            print(' clusters', len(v))
            for cid, c in list(v.items())[:3]:
                print('   ', cid, {kk: (vv if not isinstance(vv, list) or len(vv) < 12 else ('len', len(vv), vv[:6])) for kk, vv in c.items()})
        elif isinstance(v, list):
            print(' ', k, 'len', len(v), v[:5])
        else:
            print(' ', k, v if not isinstance(v, dict) else ('dict', len(v)))
