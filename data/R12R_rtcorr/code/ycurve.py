"""R12R2: cumulative yield and failures against the growth score (dB) of a hist (grow:ZM+C).
    python3 ycurve.py <hist.json> [dB thresholds comma list]"""
import sys, json
import numpy as np
H = json.load(open(sys.argv[1])); a = H['arms']['grow:ZM+C']; W = H['W']; N = H['n_total']
th = [float(x) for x in (sys.argv[2] if len(sys.argv) > 2 else '80,60,50,45,40,35,30,25,20,15,10,5,0').split(',')]
b = np.array([x[0] for x in a['bins']]); n = np.array([x[1] for x in a['bins']]); k = np.array([x[2] for x in a['bins']])
db = -b * W   # bin lower edge in -dB -> dB upper
for t in th:
    m = db >= t
    print('>= %5.1f dB  Y %.4f  k %3d  P %.2e' % (t, n[m].sum() / N, k[m].sum(), k[m].sum() / max(n[m].sum(), 1)))
