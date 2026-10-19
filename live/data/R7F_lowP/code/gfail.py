import glob, sys, numpy as np, json
d = sys.argv[1]
rows = []
for st in sorted(f[:-12] for f in glob.glob(d + '/*.engine.json')):
    qs = glob.glob(st + '.jsonl.q*.npz')
    if not qs or not glob.glob(st + '.g3m.npz'): continue
    z = np.load(qs[0]); g = np.load(st + '.g3m.npz')
    ep = 0.75 * z['pwX'] + z['pwZ']
    if len(ep) != len(g['F']):
        print('len mismatch', st, len(ep), len(g['F'])); continue
    gap = np.minimum(g['gX'], g['gZ'])
    for i in np.flatnonzero((1 - g['F'] > 1e-6) & (gap >= 40)):
        rows.append((float(gap[i]), float(ep[i]), float(1 - z['F'][i]), float(1 - g['F'][i]), float(g['gX'][i]), float(g['gZ'][i]), st.split('.')[-1], int(i)))
rows.sort(reverse=True)
print('growth failures with growth gap >= 40 dB: (gap, pass est, pass 1-F, growth 1-F, gX, gZ, chunk, idx)')
for r in rows[:25]: print('  %.1f  est_pass %.2e  passbad %.2f  growbad %.2f  gX %.1f gZ %.1f %s %d' % r)
