# End-to-end exact family contributions per attempt (agent R8G_growth), pass plus growth.
# Pools forced chunks of fchunk.py (R7H's families forced in the pass, natural background, natural growth noise) and
# returns, for each growth target D and each cut on the growth key (min(gX, gZM) in dB, the adopted grow:ZM rule), the
# exact contribution of every core class to E_p[(1 - F) 1{accepted, 1 - F > 1e-6, core}] per attempt, with 90% Poisson
# limits (R7F's lowp.py rule: classes partition the failing shots by the cores they hold, each class takes the mixture
# groups whose proposal weight R_c / beta_c is within a factor 2 of the best, a choice made on the mixtures only).
# The same pools also give the pass-alone contributions at est cuts (production pass decoder), for the check against
# R7F and R7H.
#   python3 e2e_lowp.py <out.json> <D,D> <prefix glob> [<prefix glob> ...]
import sys, json, glob, os
import numpy as np
from scipy.stats import chi2
U = lambda k: 0.5 * chi2.ppf(0.9, 2 * (k + 1))
L = lambda k: 0.5 * chi2.ppf(0.1, 2 * k) if k else 0.0
INF = 1e300; LN10 = np.log(10.0)
KCUTS = [0, 20, 30, 40, 50, 60, 70, 80, 90, 100, 110, 120, 130, 150, 200]
ECUTS = [1e-11, 1e-10, 3e-10, 1e-9, 3e-9, 1e-8, 3e-8, 1e-7, 3e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1.0]
CLS = ('X', 'XA', 'P', 'H2', 'H', 'HX', 'S', 'Q', 'T')   # S: R7H's hidden single crossings (fams.py), when counted
FAIL = 1e-6


def wdec(W):
    W = np.where(np.isfinite(W), W, INF)
    pred = (W[:, 1] < W[:, 0]).astype(np.uint8)
    lo, hi = W.min(axis=1), W.max(axis=1)
    gap = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
    return pred, gap


def zm(g):
    """A's ZM (R2M ana.zm, points.py _zm): per-class min of the joint-matching and ZT weights; F of that decision"""
    pZp, _ = wdec(g['WpZ']); pZt, _ = wdec(g['WtZ'])
    pZm, gZm = wdec(np.minimum(np.where(np.isfinite(g['WpZ']), g['WpZ'], INF), np.where(np.isfinite(g['WtZ']), g['WtZ'], INF)))
    FZm = np.where(pZm == pZp, g['F'], np.where(pZm == pZt, g['FZt'], np.nan))
    assert not np.isnan(FZm).any()
    return gZm, FZm


def cls_of(w, j):
    for c, k in (('X', 'NX'), ('XA', 'NXA'), ('P', 'NP'), ('H2', 'NH2'), ('H', 'NH'), ('HX', 'NHX'), ('S', 'NS'), ('Q', 'NQ4'), ('T', 'NT')):
        if k in w and w[k][j] > 0:
            return c
    return 'none'


def scale(beta, R, c):
    """proposal weight per unit of the class (R7H lowp.py)"""
    if c == 'Q':                     # agent R8G family Q: Q4 forcing covers the whole class (a Q5 core holds Q4 cores)
        return R['Q4'] / beta['Q4'] if beta.get('Q4', 0) > 0 else float('inf')
    b = beta.get(c, 0.0); r = R.get(c, 0.0)
    if c == 'H2' and b == 0:
        b, r = beta.get('H', 0.0), R.get('H', 0.0)
    if c in ('H', 'H2', 'HX') and b == 0:
        b, r = beta.get('T', 0.0), R.get('T', 0.0)
    if c == 'XA' and b == 0:
        return float('inf')
    if c == 'P' and b == 0:
        bh, Rh = beta.get('H', 0.0), R.get('H', 0.0)
        bx, Rx = beta.get('HX', 0.0), R.get('HX', 0.0)
        return max(Rh / bh if bh > 0 else float('inf'), Rx / bx if bx > 0 else float('inf'))
    if c == 'X' and b == 0:
        b, r = beta.get('T', 1e-300), 1.0
    return r / b if b > 0 else float('inf')


def main():
    outp, Ds = sys.argv[1], [int(x) for x in sys.argv[2].split(',')]
    pres = sorted(set(f[:-len('.w.npz')] for g in sys.argv[3:] for f in glob.glob(g + '.w.npz')))
    groups = {}
    for pre in pres:
        if not all(os.path.exists('%s.g%d.npz' % (pre, D)) for D in Ds):
            continue
        gen = json.load(open(pre + '.gen.json'))
        if gen.get('beta') == 'natural':
            continue
        N = int(json.load(open(pre + '.engine.json'))['agg']['shots'])
        key = json.dumps(sorted(gen['beta'].items()))
        gr = groups.setdefault(key, dict(beta=gen['beta'], R=gen['R'], N=0, files=0, ev={D: [] for D in Ds}, evp=[],
                                         acc=0))
        gr['N'] += N; gr['files'] += 1
        w = np.load(pre + '.w.npz')
        ws = w['s']
        gr['acc'] += len(ws)
        # pass alone (production decoder, est cut)
        for j in np.flatnonzero(1 - w['F'] > FAIL):
            gr['evp'].append((float(w['est'][j]), float(1 - w['F'][j]), float(w['w'][j]), cls_of(w, j)))
        for D in Ds:
            g = np.load('%s.g%d.npz' % (pre, D))
            assert np.array_equal(g['s'], ws), 'row mismatch ' + pre
            gZm, FZm = zm(g)
            keyv = np.minimum(g['gX'], gZm)
            for j in np.flatnonzero(1 - FZm > FAIL):
                sec = 'X' if abs(1 - FZm[j] - 0.75) < 1e-3 else ('Z' if abs(1 - FZm[j] - 1.0) < 1e-3 else 'XZ')
                gr['ev'][D].append((float(keyv[j]), float(1 - FZm[j]), float(w['w'][j]), cls_of(w, j), float(w['est'][j]),
                                    float(1 - w['F'][j]), sec, float(g['gX'][j]), float(gZm[j]), pre.split('.s')[-1], int(ws[j]),
                                    key))
    res = dict(chunks=sum(g['files'] for g in groups.values()), N=sum(g['N'] for g in groups.values()),
               groups=[dict(beta=g['beta'], N=g['N'], files=g['files'], acc=g['acc']) for g in groups.values()], D={})
    best = {}
    for c in CLS:
        m = min(scale(g['beta'], g['R'], c) for g in groups.values())
        best[c] = [g for g in groups.values() if scale(g['beta'], g['R'], c) <= 2 * m] if m < float('inf') else []
    res['choice'] = {c: dict(N=sum(g['N'] for g in best[c]), wmax=max(scale(g['beta'], g['R'], c) for g in best[c]),
                             groups=[k for k, g in groups.items() if any(g is b for b in best[c])]) if best[c]
                     else dict(N=0, wmax=None, uncovered=True, groups=[]) for c in CLS}

    def table(evkey, cuts, sel):
        rows = []
        for cut in cuts:
            row = dict(cut=cut); tot = hi = 0.0
            for c in CLS:
                gl = best[c]
                if not gl:                  # no group forces this class (e.g. S before R7H's family S was added)
                    row[c] = dict(k=0, A=0.0, A_hi=0.0, uncovered=True)
                    continue
                N = sum(g['N'] for g in gl)
                wmax = max(scale(g['beta'], g['R'], c) for g in gl)
                e = [x for g in gl for x in evkey(g) if x[3] == c and sel(x, cut)]
                k = len(e); s = sum(x[1] * x[2] for x in e) / N
                wbar = (sum(x[1] * x[2] for x in e) / k) if k else wmax
                row[c] = dict(k=k, A=s, A_hi=U(k) * wbar / N)
                tot += s; hi += U(k) * wbar / N
            row['A'] = tot; row['A_hi'] = hi
            rows.append(row)
        return rows
    res['pass'] = table(lambda g: g['evp'], ECUTS, lambda x, cut: x[0] <= cut)
    for D in Ds:
        res['D'][str(D)] = dict(rows=table(lambda g, D=D: g['ev'][D], KCUTS, lambda x, cut: x[0] >= cut),
                                events=sorted([x for g in groups.values() for x in g['ev'][D]], reverse=True)[:2000])
    json.dump(res, open(outp, 'w'), indent=1)
    print('%d chunks, %d forced shots, groups %s' % (res['chunks'], res['N'], [(g['N'], g['acc']) for g in groups.values()]))
    for D in Ds:
        print('== D = %d: growth key cut | per class k, A per attempt [90%% hi] | total' % D)
        for r in res['D'][str(D)]['rows']:
            print('%5d dB | ' % r['cut'] + ' '.join('%s %d %.1e[%.1e]' % (c, r[c]['k'], r[c]['A'], r[c]['A_hi']) for c in CLS) +
                  ' | %.2e [%.2e]' % (r['A'], r['A_hi']))
    print('== pass alone, est cut')
    for r in res['pass']:
        print('%8.0e | ' % r['cut'] + ' '.join('%s %d %.1e[%.1e]' % (c, r[c]['k'], r[c]['A'], r[c]['A_hi']) for c in CLS) +
              ' | %.2e [%.2e]' % (r['A'], r['A_hi']))


if __name__ == '__main__':
    main()
