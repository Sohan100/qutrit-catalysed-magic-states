# Pool forced-core IS chunks (isw.py outputs) and give the exact family contributions per attempt at each est cut,
# split by core class (X: holds an X_L core, H: a hidden-transient core and no X core, T: only neighbourhood triples).
# Agent R7F_lowP.   python3 lowp.py <out.json> <w.npz glob> [<w.npz glob> ...]
import sys, json, glob, os
import numpy as np
from scipy.stats import chi2
U = lambda k: 0.5 * chi2.ppf(0.9, 2 * (k + 1))
L = lambda k: 0.5 * chi2.ppf(0.1, 2 * k) if k else 0.0
CUTS = [1e-11, 1e-10, 3e-10, 1e-9, 3e-9, 1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 3e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1.0]
outp = sys.argv[1]
files = sorted(set(f for g in sys.argv[2:] for f in glob.glob(g)))
N = 0; ev = []; maxw = {}
for f in files:
    gen = json.load(open(f[:-6] + '.gen.json'))
    eng = json.load(open(f[:-6] + '.engine.json'))
    n = int(eng['agg']['shots']); N += n
    for m, b in gen['beta'].items():
        maxw[m] = max(maxw.get(m, 0), gen['R'][m] / b if b > 0 else 0)
    z = np.load(f)
    bad = 1 - z['F']
    for i in np.flatnonzero(bad > 1e-6):
        cls = 'X' if z['NX'][i] > 0 else ('H' if z['NH'][i] > 0 else 'T')
        ev.append((float(z['est'][i]), float(bad[i]), float(z['w'][i]), cls, n))
res = dict(files=len(files), N=N, maxw=maxw, rows=[])
for c in CUTS:
    row = dict(cut=c)
    tot = 0.0; hi = 0.0
    for cls in ('X', 'H', 'T'):
        e = [x for x in ev if x[3] == cls and x[0] <= c]
        k = len(e); s = sum(x[1] * x[2] for x in e) / N
        wbar = (sum(x[2] for x in e) / k) if k else maxw.get(cls, 0)
        row[cls] = dict(k=k, A=s, A_hi=U(k) * wbar / N, A_lo=L(k) * wbar / N if k else 0.0)
        tot += s; hi += U(k) * wbar / N
    row['A'] = tot; row['A_hi'] = hi
    res['rows'].append(row)
res['events'] = sorted([(x[0], x[1], x[2], x[3]) for x in ev])
json.dump(res, open(outp, 'w'), indent=1)
print('%d chunks, %d forced shots, %d failures; max weights %s' % (len(files), N, len(ev), {k: '%.2e' % v for k, v in maxw.items()}))
print('    cut |   X: k   A/attempt   | H: k   A/attempt   [90%% hi] | T: k   A/attempt  [hi]')
for r in res['rows']:
    print('%8.0e | %4d %9.2e | %4d %9.2e [%8.2e] | %4d %9.2e [%8.2e]' % (r['cut'], r['X']['k'], r['X']['A'], r['H']['k'], r['H']['A'], r['H']['A_hi'],
          r['T']['k'], r['T']['A'], r['T']['A_hi']))
