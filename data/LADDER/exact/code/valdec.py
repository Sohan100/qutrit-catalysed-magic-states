# validate dec.py against a production chunk: same shots, f1 fitted on the chunk itself -> must reproduce the npz
import sys, json, gzip, numpy as np
sys.path.insert(0, sys.path[0])
from dec import Dec
pir, q, shots, npz, f1 = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5]
rows = [json.loads(l) for l in gzip.open(shots, 'rt')]
D = Dec(pir, q)
D.fit_f1(rows, f1)
D2 = Dec(pir, q, f1)
keep, r = D2.run(rows)
z = np.load(npz)
print('accepted', int(r['ok'].sum()), 'npz rows', len(z['F']))
for k in ('gX', 'gZ', 'F'):
    d = np.abs(r[k] - z[k])
    print(k, 'max abs diff', float(d.max()), 'n diff>1e-9', int((d > 1e-9).sum()))
print('fails', int((1 - r['F'] > 1e-6).sum()), int((1 - z['F'] > 1e-6).sum()))
