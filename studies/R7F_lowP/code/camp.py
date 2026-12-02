# Campaign direct counts and the decoder's own summed estimate per cut, for the adopted arms (agent R7F_lowP).
#   python3 camp.py <family> <out.json> <stem glob>
import sys, json, glob, os
import numpy as np
sys.path.insert(0, os.path.expanduser('~/mnt/qcat/studies/R4V_verify/stack'))
import points
from scipy.stats import chi2
def mycurve(est, bad, nt, V=None):
    return dict(est=np.asarray(est, float), bad=np.clip(np.asarray(bad, float), 0, None), nt=float(nt))
points.curve = mycurve
fam, outp, g = sys.argv[1], sys.argv[2], sys.argv[3]
stems = points.stems_of([g])
res = {'deep': points.fam_deep, 'compact': points.fam_compact}[fam](stems)
U = lambda k: 0.5 * chi2.ppf(0.9, 2 * (k + 1))
out = dict(n_chunks=res['n_chunks'], n_total=res['n_total'], arms={})
for name, a in res['arms'].items():
    e, b, nt = a['est'], a['bad'], a['nt']
    fin = np.isfinite(e); e, b = e[fin], b[fin]
    grow = name.startswith('grow')
    q = 1.0 / (1.0 + 10 ** (np.minimum(-e, 300) / 10.0)) if grow else e
    o = np.argsort(e, kind='stable'); e, b, q = e[o], b[o], q[o]
    rows = []
    cuts = [-g for g in (120, 110, 100, 90, 80, 70, 60, 50, 40, 30)] if grow else [1e-11, 1e-10, 3e-10, 1e-9, 3e-9, 1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 1e-5, 1e-4, 1e-3]
    for c in cuts:
        n = int(np.searchsorted(e, c, side='right'))
        k = int((b[:n] > 1e-6).sum())
        rows.append(dict(cut=c, n=n, Y=n / nt, k=k, P=float(b[:n].sum() / n) if n else None, P_hi=U(k) / n if n else None,
                         sum_q=float(q[:n].sum()), Pq=float(q[:n].sum() / n) if n else None))
    fl = np.flatnonzero(b > 1e-6)
    out['arms'][name] = dict(n_total=nt, n_acc=len(e), Ymax=len(e) / nt, k_all=len(fl), rows=rows,
                             lowest_fail=[(float(e[i]), float(b[i]), (i + 1) / nt) for i in fl[:8]])
json.dump(out, open(outp, 'w'), indent=1)
for name, a in out['arms'].items():
    print('%-12s n_acc %d Ymax %.3f k_all %d lowest failing cut %s' % (name, a['n_acc'], a['Ymax'], a['k_all'], ['%.3g' % x[0] for x in a['lowest_fail'][:3]]))
    for r in a['rows']:
        if r['n']:
            print('    cut %9.3g Y %.4f n %7d k %3d P_hi %.2e | decoder-est P %.2e' % (r['cut'], r['Y'], r['n'], r['k'], r['P_hi'], r['Pq']))
