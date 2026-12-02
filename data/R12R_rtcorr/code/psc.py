"""R12R pass-level screen (ideal final round, arm pass:C): per-attempt yield at P <= 1e-5 / 3e-6 / 1e-6 from the t60t
npz (production rows, key est = 0.75 pwX + pwZ) and the C stage npz (recovered rows, key + est_cat); failures
1 - F > 1e-6; P = mean infidelity of the kept rows; cuts at bin edges (log10 width 0.02) so no tie group is split.
    python3 psc.py <tag> [<tag> ...]      (tag = chunk stem without extension; q npz found by glob)
Also prints Ymax and the production / recovered / RC-row counts when the rows file is readable."""
import sys, glob, json, os
import numpy as np
from scipy.stats import chi2
W = 0.02
keys, bads = [], []
N = 0; nprod = nrec = 0
for tag in sys.argv[1:]:
    eng = json.load(open(tag + '.engine.json'))['agg']
    N += int(eng['shots'])
    z = np.load(sorted(glob.glob(tag + '.jsonl.q*.npz'))[0])
    ec = np.load(tag + '.rcest.npz')['est'] if os.path.exists(tag + '.rcest.npz') else 0.0
    keys.append(0.75 * z['pwX'] + z['pwZ'] + ec); bads.append(1 - z['F']); nprod += len(z['F'])
    if os.path.exists(tag + '.r2iC.npz'):
        c = np.load(tag + '.r2iC.npz')
        if 'idx_rec' in c.files and len(c['idx_rec']):
            keys.append(0.75 * c['pwX'] + c['pwZ'] + c['est_cat']); bads.append(1 - c['F']); nrec += len(c['F'])
s = np.concatenate(keys); b = np.concatenate(bads)
x = np.floor(np.log10(np.maximum(s, 1e-300)) / W).astype(np.int64)
u, inv = np.unique(x, return_inverse=True)
n = np.bincount(inv, minlength=len(u)); k = np.bincount(inv, weights=(b > 1e-6), minlength=len(u)); inf = np.bincount(inv, weights=b, minlength=len(u))
cn, ck, ci = np.cumsum(n), np.cumsum(k), np.cumsum(inf)
ul = lambda kk: 0.5 * chi2.ppf(0.9, 2 * (kk + 1))
out = ['N %d prod %d rec %d Ymax %.4f k_all %d' % (N, nprod, nrec, cn[-1] / N, ck[-1])]
for P in (1e-5, 3e-6, 1e-6):
    ok = np.flatnonzero(ci / np.maximum(cn, 1) <= P)
    j = ok.max() if len(ok) else -1
    out.append('Y@%.0e %s' % (P, 'none' if j < 0 else '%.4f (k%d, P90 %.1e)' % (cn[j] / N, ck[j], ul(ck[j]) / cn[j])))
print(' | '.join(out))
