"""print calibration rows: Tesseract gap (dB) against free GARI features"""
import sys, numpy as np
DB = 10 / np.log(10)
for D in sys.argv[1:]:
    z = np.load(D + '.dec.npz'); o = np.load(D + '.calgap.npz')
    r = o['rows']; g = o['gap'] * DB; F = z['F'][r]
    W = o['Wc']
    chat = o['chat']
    # is the double-flip class ever the minimum of the other classes
    oth = W.copy(); oth[np.arange(len(r)), chat] = np.inf
    amin = np.argmin(oth, axis=1)
    dbl = (amin == (chat ^ 3))
    print(D.split('/')[-1], 'rows', len(r), 'cpu/row %.1f' % o['cpu'].sum(1).mean(), 'double-flip class is the min other in', int(dbl.sum()),
          'tess own class != GARI class in', int((np.nanargmin(np.where(np.isnan(W), np.inf, W), axis=1) != chat).sum()))
    feats = dict(nev=z['nev'][r], its0=z['its'][r, 0], its1=z['its'][r, 1], nc0=z['nconv'][r, 0], nc1=z['nconv'][r, 1],
                 wab0=z['wab'][r, 0], wab1=z['wab'][r, 1], Wown=W[np.arange(len(r)), chat])
    o2 = np.argsort(g)
    print('  lowest gaps:')
    for i in o2[:12]:
        print('   row %5d gap %7.1f dB F %.3f ' % (r[i], g[i], F[i]) + ' '.join('%s %.1f' % (k, v[i]) for k, v in feats.items()))
    for k, v in feats.items():
        c = np.corrcoef(v, np.nan_to_num(g, neginf=-50))[0, 1]
        print('  corr(gap, %s) = %.2f' % (k, c))
    print('  gap quantiles dB', np.round(np.nanpercentile(g, [0, 1, 5, 10, 25, 50]), 1))
