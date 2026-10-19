# list the lowest-est failures of the production pass (t60t) and of growth in campaign chunks
import glob, json, sys, os
import numpy as np
d = sys.argv[1]
stems = sorted(f[:-12] for f in glob.glob(d + '/*.engine.json'))
nt = 0; E = []; B = []; G = []; GB = []; tags = []
for st in stems:
    n = int(json.load(open(st + '.engine.json'))['agg']['shots']); nt += n
    qs = sorted(glob.glob(st + '.jsonl.q*.npz'))
    if not qs: continue
    z = np.load(qs[0])
    ep = 0.75 * z['pwX'] + z['pwZ']; bp = 1 - z['F']
    E.append(ep); B.append(bp)
    if os.path.exists(st + '.g3m.npz'):
        g = np.load(st + '.g3m.npz')
        G.append(-np.minimum(g['gX'], g['gZ'])); GB.append(1 - g['F'])
E = np.concatenate(E); B = np.concatenate(B)
fin = np.isfinite(E)
print('chunks', len(stems), 'attempts', nt, 'accepted(prod)', fin.sum(), 'Y', fin.sum() / nt)
o = np.argsort(E[fin]); e = E[fin][o]; b = B[fin][o]
fi = np.flatnonzero(b > 1e-6)
print('failures', len(fi), 'lowest est failures (rank, Y, est, 1-F):')
for i in fi[:15]:
    print('  %8d %.4f %.2e %.3f' % (i, (i + 1) / nt, e[i], b[i]))
for t in (1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 1e-9, 1e-10):
    m = e <= t
    print('est<=%.0e: n %d Y %.4f fails %d sum_est %.3g sum_bad %.3g' % (t, m.sum(), m.sum() / nt, (b[m] > 1e-6).sum(), e[m].sum(), b[m].sum()))
if G:
    G = np.concatenate(G); GB = np.concatenate(GB)
    o = np.argsort(G); g = G[o]; gb = GB[o]
    fi = np.flatnonzero(gb > 1e-6)
    print('growth prod: n', len(g), 'failures', len(fi))
    for i in fi[:10]:
        print('  %8d %.4f gap %.1f dB 1-F %.3f' % (i, (i + 1) / nt, -g[i], gb[i]))
