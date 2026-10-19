# Details of growth X-sector failures in campaign chunks (agent R8G).
import sys, glob, json, os
import numpy as np
INF = 1e300; LN10 = np.log(10.0)
d = sys.argv[1]; thr = float(sys.argv[2])
for g in sorted(glob.glob(d + '/*.g3m.npz')):
    st = g[:-len('.g3m.npz')]
    z = np.load(g)
    F = z['F']; gX = z['gX']
    bad = np.flatnonzero((1 - F > 1e-6) & (gX >= thr))
    if not len(bad): continue
    for i in bad:
        print(os.path.basename(st), 'i', i, 'row', int(z['idx'][i]), 'gX %.1f gXu %.1f' % (gX[i], z['gXu'][i]), 'WX', np.round(z['WX'][i], 2), 'nvarX', int(z['nvarX'][i]), 'ovX', bool(z['ovX'][i]), 'nfg', int(z['nfg'][i]), 'aX', int(z['aX'][i]), 'obsX', int(z['obsX'][i]), 'FZt %.3f' % z['FZt'][i])
    # population stats
print('keys', list(z.keys()))
