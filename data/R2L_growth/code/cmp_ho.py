"""Held-out comparison of growth variants: P at Y and Y at P for the production joint decoder (prod) and A's ZM,
counted failures with the 90% Poisson limits of dmc_lib, plus the paired change on the same pass shots.
    python3 cmp_ho.py --base 'A/*.cand.npz' --var 'out/*.center.r0.npz' [--name center]"""
import numpy as np, glob, sys, os, argparse, json, re
for _p in ('@QCAT_ROOT@/data/A_growth3/code', '@QCAT_ROOT@/data/A_growth3/code'):
    if os.path.isdir(_p):
        sys.path.insert(0, _p)
for _p in ('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc'):
    if os.path.isdir(_p):
        sys.path.insert(0, _p)
from dmc_lib import Point
import anam
def _load(files):
    zs = [dict(np.load(f)) for f in files]
    nt = sum(int(z['n_total']) for z in zs)
    keys = set(zs[0])
    for z in zs: keys &= set(z)
    d = {k: np.concatenate([z[k] for z in zs]) for k in keys if np.ndim(zs[0][k]) > 0}
    d['chunk'] = np.concatenate([np.full(len(z['F']), i) for i, z in enumerate(zs)])
    return d, nt
anam.load = _load
def y_at_p(pt, target):
    n = np.arange(1, len(pt.est) + 1)
    P = pt.cs[1:] / n
    ok = np.flatnonzero(P <= target)
    if not len(ok):
        return None
    nmax = ok[-1] + 1
    return dict(Y=nmax / pt.n_total, n=int(nmax), k=int(pt.ck[nmax]))
def seed(f):
    return int(re.search(r'\.s(\d+)\.', os.path.basename(f)).group(1))
ap = argparse.ArgumentParser(); ap.add_argument('--base', nargs='+'); ap.add_argument('--var', nargs='+'); ap.add_argument('--name', default='var')
ap.add_argument('--ys', default='0.3,0.25,0.2'); ap.add_argument('--json', default=None)
a = ap.parse_args()
fb = {seed(f): f for p in a.base for f in glob.glob(p)}
fv = {seed(f): f for p in a.var for f in glob.glob(p)}
common = sorted(set(fb) & set(fv))
print('chunks', common)
db, ntb = anam.load([fb[s] for s in common])
dv, ntv = anam.load([fv[s] for s in common])
assert ntb == ntv and np.array_equal(db['idx'], dv['idx'])
nt = ntb
Cb, Cv = anam.cands(db), anam.cands(dv)
ys = [float(x) for x in a.ys.split(',')]
res = {}
for dec in ('prod', 'ZM'):
    for lab, C in (('base', Cb), (a.name, Cv)):
        s, F = C[dec]
        pt = Point(s, 1 - F, nt)
        cells, row = [], {}
        for Y in ys:
            r = pt.at_yield(Y); row['P@%g' % Y] = r
            cells.append('-' if r is None else ('%.2g (k%d, <%.2g)' % (r['P'], r['k'], r['P_hi']) if r['k'] else '<%.2g (k0)' % r['P_hi']))
        for tgt in (1e-5, 3e-6):
            r = y_at_p(pt, tgt); row['Y@%g' % tgt] = r
            cells.append('-' if r is None else '%.3f (k%d)' % (r['Y'], r['k']))
        res['%s/%s' % (dec, lab)] = row
        print('%-4s %-7s | %s' % (dec, lab, ' | '.join(cells)))
    sb, Fb = Cb[dec]; sv, Fv = Cv[dec]
    row = []
    for Y in ys:
        n = int(np.ceil(Y * nt - 1e-9))
        if n > len(sb): continue
        ab = np.zeros(len(sb), bool); ab[np.argsort(sb, kind='stable')[:n]] = True
        av = np.zeros(len(sv), bool); av[np.argsort(sv, kind='stable')[:n]] = True
        fbm = ab & (1 - Fb > 1e-6); fvm = av & (1 - Fv > 1e-6)
        row.append('Y%.2f chg %d k %d->%d (-%d +%d)' % (Y, (ab != av).sum() // 2, fbm.sum(), fvm.sum(), (fbm & ~fvm).sum(), (fvm & ~fbm).sum()))
    print('   paired %s: %s' % (dec, ' | '.join(row)))
print('N_total %d, catalyst-accepted %d; all-shot failures base prod %d, %s prod %d; growth-kind (F0=1) base %d, %s %d' % (
    nt, len(db['F']), (1 - db['F'] > 1e-6).sum(), a.name, (1 - dv['F'] > 1e-6).sum(),
    ((1 - db['F'] > 1e-6) & (1 - db['F0'] < 1e-6)).sum(), a.name, ((1 - dv['F'] > 1e-6) & (1 - dv['F0'] < 1e-6)).sum()))
if a.json:
    json.dump(dict(chunks=common, n_total=nt, rows=res), open(a.json, 'w'), indent=1, default=float)
