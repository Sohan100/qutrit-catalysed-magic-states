"""Quick analysis of g3run npz outputs: failures at equal yield for several scores.
    python3 ana_chunk.py file.npz [file.npz ...]"""
import sys, numpy as np
YS = (0.5, 0.33, 0.3, 0.25, 0.2, 0.15, 0.1, 0.05, 0.02, 0.01)
def at(score, bad, nt):
    o = np.argsort(-score, kind='stable'); b = bad[o]; k = np.cumsum(b > 1e-6); s = np.cumsum(b)
    out = []
    for Y in YS:
        n = int(np.ceil(Y * nt))
        if n > len(b): out.append('   -   '); continue
        out.append('%3d/%.2g' % (k[n-1], score[o][n-1]))
    return ' '.join('%11s' % x for x in out)
zs = [np.load(f) for f in sys.argv[1:]]
cat = lambda k: np.concatenate([z[k] for z in zs])
nt = sum(int(z['n_total']) for z in zs)
F, F0 = cat('F'), cat('F0')
print('n_total %d n_ok %d; failures at gap 0: joint %d, pass-only %d' % (nt, len(F), (1-F>1e-6).sum(), (1-F0>1e-6).sum()))
print('%-28s' % 'score \\ yield', ' '.join('%11s' % Y for Y in YS))
rows = [('pass-only LiftGap2 gap', np.minimum(cat('gX0'), cat('gZ0')), 1 - F0),
        ('pass-only est', -(0.75 * cat('pwX0') + cat('pwZ0')), 1 - F0),
        ('joint gap', np.minimum(cat('gX'), cat('gZ')), 1 - F),
        ('joint est', -(0.75 * cat('pwX') + cat('pwZ')), 1 - F),
        ('joint, Z jm gap', np.minimum(cat('gX'), cat('gZjm')), 1 - cat('Fjm')),
        ('pass-part gap only', np.minimum(cat('gXp'), cat('gZp')), 1 - F),
        ]
for lab, sc, bad in rows:
    print('%-28s' % lab, at(sc, bad, nt))
bad = 1 - F > 1e-6
print('joint failures: X-part gaps gXp<gXg %d ; Z-part gZp<gZg %d' % ((bad & (cat('gXp') < cat('gXg'))).sum(), (bad & (cat('gZp') < cat('gZg'))).sum()))
# which sector: compare with Fjm and classes
print('F classes of joint failures:', np.unique(np.round(F[bad], 3), return_counts=True))
