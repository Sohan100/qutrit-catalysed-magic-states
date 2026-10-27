"""Which failures sit inside each yield row of the s8c corr arm (R11C_catcorr).

    python fails11c.py '<s8c stem glob>'

Same tie-safe cut on est = 0.75 pwX + pwZ as cmp11c. Failure types from the exact output fidelity F after the
decoders' correction: logical X (F = 1/4), logical Z (F = 0), and leak damage (any other 1 - F > 1e-6, mostly
F = 1/2 from a revealed column parity)."""
import glob
import sys

import numpy as np

S, F = [], []
nt = 0
for st in sorted(p[:-len('.engine.json')] for p in glob.glob(sys.argv[1] + '.engine.json')):
    q = sorted(glob.glob(st + '.jsonl.q*.npz'))
    if not q:
        continue
    z = np.load(q[0])
    S.append(0.75 * z['pwX'] + z['pwZ'])
    F.append(z['F'])
    import json
    nt += json.load(open(st + '.engine.json'))['agg']['shots']
s, f = np.concatenate(S), np.concatenate(F)
o = np.argsort(s, kind='stable')
s, f = s[o], f[o]
bad = np.clip(1 - f, 0, None)
cum = np.cumsum(bad) / np.arange(1, len(bad) + 1)
edge = np.r_[s[1:] != s[:-1], True]
isX = np.abs(f - 0.25) < 1e-6
isZ = f < 1e-6
leak = (bad > 1e-6) & ~isX & ~isZ
half = np.abs(f - 0.5) < 1e-3
print('attempts %d, kept by the catalyst side %d (%.4f)' % (nt, len(s), len(s) / nt))
print('all kept shots: logical X %d, logical Z %d, leak %d (of which F = 1/2: %d)' % (
    isX.sum(), isZ.sum(), leak.sum(), (leak & half).sum()))
for P in (1e-4, 3e-5, 1e-5, 3e-6, 1e-6):
    okk = np.flatnonzero(edge & (cum <= P))
    if not len(okk):
        print('P <= %g: nothing' % P)
        continue
    n = okk[-1] + 1
    print('P <= %g: Y %.4f, kept %d, logical X %d, logical Z %d, leak %d' % (
        P, n / nt, n, isX[:n].sum(), isZ[:n].sum(), leak[:n].sum()))
# where in the ranking the first failures of each kind appear
for name, m in (('logical X', isX), ('logical Z', isZ), ('leak', leak)):
    idx = np.flatnonzero(m)
    print('first %-9s failures at kept-rank yields %s' % (name, ', '.join('%.4f' % (i / nt) for i in idx[:5])))
