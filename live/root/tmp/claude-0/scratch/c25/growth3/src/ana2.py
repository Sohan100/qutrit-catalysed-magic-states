"""Failures at equal yield for the pilot npz files (joint decoder variants vs the pass alone).
    python3 ana2.py file.npz [...]"""
import sys, numpy as np
YS = (0.5, 0.33, 0.3, 0.25, 0.2, 0.15, 0.1, 0.05, 0.02, 0.01)
def at(score, bad, nt):
    o = np.argsort(-score, kind='stable'); b = bad[o]; k = np.cumsum(b > 1e-6)
    out = []
    for Y in YS:
        n = int(np.ceil(Y * nt))
        out.append('   -   ' if n > len(b) else '%3d/%.3g' % (k[n-1], score[o][n-1]))
    return ' '.join('%11s' % x for x in out)
def main(files):
    zs = [np.load(f) for f in files]
    cat = lambda k: np.concatenate([z[k] for z in zs])
    nt = sum(int(z['n_total']) for z in zs)
    F, F0 = cat('F'), cat('F0')
    rows = [('pass-only production gap', np.minimum(cat('gX0'), cat('gZ0')), 1 - F0),
            ('pass-only production est', -(0.75 * cat('pwX0') + cat('pwZ0')), 1 - F0),
            ('joint gap (X fact, Z joint matching)', np.minimum(cat('gX'), cat('gZ')), 1 - F),
            ('joint est', -cat('est'), 1 - F)]
    if all('Ffz' in z.files for z in zs):
        rows.append(('joint gap, Z factorized', np.minimum(cat('gX'), cat('gZfz')), 1 - cat('Ffz')))
    print('n_total %d, catalyst-accepted %d' % (nt, len(F)))
    print('%-38s' % 'score \\ yield', ' '.join('%11s' % Y for Y in YS))
    for lab, sc, bad in rows:
        print('%-38s' % lab, at(sc, bad, nt))
    print('failures at gap 0: joint %d, pass-only %d' % ((1 - F > 1e-6).sum(), (1 - F0 > 1e-6).sum()))
if __name__ == '__main__':
    main(sys.argv[1:])
