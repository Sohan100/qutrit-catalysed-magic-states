"""Compare a chunk's outputs (prefix of a reference chunk) with the reference outputs restricted to the same rows
(agent R4S).    python cmp_ref.py <stem> <ref_bb6> <ref_post> <ref_dec> <ref_dec30> <ref_vol2>"""
import sys, pickle
import numpy as np
st, rbb, rpo, rde, rd30, rvo = sys.argv[1:7]
a = np.load(st + '.bb6.npz'); b = np.load(rbb)
nrow = int(a['n_rows'])
kb = b['idx'] < nrow
print('bb6: rows %d, ok %d vs ref %d' % (nrow, len(a['idx']), kb.sum()), 'idx equal', np.array_equal(a['idx'], b['idx'][kb]))
for k in ('F', 'pwX', 'pwZ', 'wX', 'wZ'):
    x, y = a[k], b[k][kb]
    print('  %s max abs diff %.3g, n differ(>1e-9 rel) %d' % (k, np.nanmax(np.abs(x - y)) if len(x) else 0, int((~np.isclose(x, y, rtol=1e-9, atol=1e-12)).sum())))
pa = pickle.load(open(st + '.post.pkl', 'rb')); pb = pickle.load(open(rpo, 'rb'))
ra = pa['rec']; rb = pb['rec'][pb['rec'] < nrow]
print('post: rec %d vs ref %d, equal %s' % (len(ra), len(rb), np.array_equal(ra, rb)))
ea = np.array([pa['infos'][int(i)]['est_cat'] for i in ra]); eb = np.array([pb['infos'][int(i)]['est_cat'] for i in rb])
if len(ra) == len(rb): print('  est_cat max rel diff %.3g' % np.max(np.abs(ea - eb) / np.maximum(eb, 1e-300)))
da = np.load(st + '.dec.npz'); db = np.load(rde)
ka = np.argsort(da['idx_rec']); kb2 = np.flatnonzero(db['idx_rec'] < nrow); kb2 = kb2[np.argsort(db['idx_rec'][kb2])]
print('dec: rec %d vs ref %d, idx equal %s' % (len(ka), len(kb2), np.array_equal(da['idx_rec'][ka], db['idx_rec'][kb2])))
if len(ka) == len(kb2):
    for k in ('est', 'F', 'pwX', 'pwZ'):
        x, y = da[k][ka], db[k][kb2]
        fin = np.isfinite(x) | np.isfinite(y)
        nd = int((~np.isclose(x[fin], y[fin], rtol=1e-6, atol=1e-12)).sum())
        print('  %s: differ %d of %d finite' % (k, nd, fin.sum()))
    print('  accepted (finite est) %d vs %d; failures among accepted %d vs %d' % (np.isfinite(da['est']).sum(), np.isfinite(db['est'][kb2]).sum(),
          ((da['F'] < 1 - 1e-6) & np.isfinite(da['est'])).sum(), ((db['F'][kb2] < 1 - 1e-6) & np.isfinite(db['est'][kb2])).sum()))
d3a = np.load(st + '.dec30.npz'); d3b = np.load(rd30)
x, y = d3a['est30'][ka], d3b['est30'][kb2]
fin = np.isfinite(x) | np.isfinite(y)
print('dec30: est30 differ %d of %d finite; F30 differ %d' % (int((~np.isclose(x[fin], y[fin], rtol=1e-6, atol=1e-12)).sum()), fin.sum(),
      int((~np.isclose(d3a['F30'][ka], d3b['F30'][kb2], rtol=1e-9)).sum())))
va = np.load(st + '.vol2.npz'); vb = np.load(rvo)
for k in ('t_prod', 't_E2', 't_E3', 'quiet'):
    print('vol2 %s equal on rows: %s' % (k, np.array_equal(va[k], vb[k][:len(va[k])])))
