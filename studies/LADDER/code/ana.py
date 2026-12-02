"""Pool the chunks of ladder points and score them (rules of c25/COMMON.md: exact F from the engine, a failure is
1-F > 1e-6, 90% one-sided Poisson limit 2.303/N_acc when a cut keeps no failure, tie-safe cuts at bin edges).

    python3 ana.py [<run dir> ...]        default: every studies/LADDER/out/<name>_<noise>_<p> folder
    python3 ana.py --json out.json ...    also write every point's numbers

Score of a kept attempt: g = min(gX, gZ) in dB, the smaller complementary gap of the two outer sectors (t60t, with
the catalyst transients in the Z sector). A cut at g >= G keeps the attempts whose score is at least G. We report the
cuts on a dB grid and in fault units u = G / (10 log10(1/p)), the number of fault weights the decoder's best
explanation beats the other logical class by.
"""
import glob, json, math, os, sys
import numpy as np

L = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
FAIL = 1e-6


def load_point(W):
    N = 0
    g, F = [], []
    chunks = 0
    for ej in sorted(glob.glob(W + '/*.engine.json')):
        stem = ej[:-len('.engine.json')]
        npz = glob.glob(stem + '.jsonl.q*.npz')
        if not npz:
            continue
        e = json.load(open(ej))['agg']
        d = np.load(npz[0])
        N += e['shots']
        g.append(np.minimum(d['gX'], d['gZ']))
        F.append(d['F'])
        chunks += 1
    if not chunks:
        return None
    return dict(N=N, g=np.concatenate(g), F=np.concatenate(F), chunks=chunks)


def curve(pt, cuts):
    g, inf = pt['g'], 1 - pt['F']
    fail = inf > FAIL
    out = []
    for G in cuts:
        acc = g >= G
        n = int(acc.sum())
        k = int((fail & acc).sum())
        kq = int((fail & acc & (np.abs(pt['F'] - 0.25) < 1e-6)).sum())     # F = 1/4: Xhat_L-type output error
        k0 = int((fail & acc & (pt['F'] < 1e-6)).sum())                      # F = 0: Zbar-type output error
        kh = int((fail & acc & (np.abs(pt['F'] - 0.5) < 1e-6)).sum())       # F = 1/2: output in a Zbar eigenstate
        P = float(inf[acc].sum() / n) if n else float('nan')
        out.append(dict(G=float(G), Y=n / pt['N'], n=n, k=k, kq=kq, k0=k0, kh=kh, P=P,
                        P90=(2.303 / n if (n and k == 0) else None)))
    return out


def parse(W):
    name, noise, p = os.path.basename(W).rsplit('_', 2)
    return name, noise, float(p)


def main():
    a = sys.argv[1:]
    js = None
    if '--json' in a:
        i = a.index('--json'); js = a[i + 1]; del a[i:i + 2]
    dirs = a or sorted(d for d in glob.glob(L + '/out/*_*_*') if os.path.isdir(d) and not d.endswith('test'))
    res = {}
    for W in dirs:
        try:
            name, noise, p = parse(W)
        except ValueError:
            continue
        pt = load_point(W)
        if pt is None:
            continue
        unit = 10 * math.log10(1 / p)
        dbcuts = [0, 10, 20, 30, 40, 50, 60, 80, 100]
        ucuts = [u * unit for u in (0.5, 1, 1.5, 2, 2.5, 3, 4, 5)]
        cd = curve(pt, dbcuts); cu = curve(pt, ucuts)
        res[os.path.basename(W)] = dict(name=name, noise=noise, p=p, N=pt['N'], chunks=pt['chunks'], db=cd, units=cu)
        print('== %s %s p=%g  N=%d (%d chunks)  Ymax %.4f' % (name, noise, p, pt['N'], pt['chunks'], cd[0]['Y']))
        for lab, rows, xs in (('dB', cd, dbcuts), ('u', cu, (0.5, 1, 1.5, 2, 2.5, 3, 4, 5))):
            print('   ' + '  '.join('%s%g: Y %.4f P %s k%d(%d/%d)' % (lab, x, r['Y'],
                  ('%.2e' % r['P']) if r['k'] else ('<%.1e' % r['P90'] if r['P90'] else '-'), r['k'], r['kq'], r['k0'])
                  for x, r in zip(xs, rows)))
    if js:
        json.dump(res, open(js, 'w'), indent=1)


if __name__ == '__main__':
    main()
