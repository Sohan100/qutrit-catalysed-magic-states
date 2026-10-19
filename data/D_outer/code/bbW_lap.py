# set 2b held-out: production light-shot rule (W <= 20) against the relaxed rule (W <= 30), paired on the same shots
import sys, glob, json, os
import numpy as np
from scipy.stats import chi2
def ul(k, cl=0.9): return 0.5 * chi2.ppf(cl, 2 * (k + 1))
def ll(k, cl=0.9): return 0.5 * chi2.ppf(1 - cl, 2 * max(k, 1)) if k > 0 else 0.0
FAIL = 1e-6
def load(files):
    E = []
    for f in files:
        try:
            z = np.load(f)
        except Exception as e:
            continue
        ej = f.replace('.jsonl.bb6.npz', '.engine.json')
        nt = json.load(open(ej))['agg']['shots']
        E.append((z, nt, f))
    return E
def point(E, W):
    est, bad, nt = [], [], 0
    for z, n, f in E:
        e = 0.75 * np.minimum(z['pwX'], .5) + np.minimum(z['pwZ'], .5)
        wm = np.maximum(z['wX'].min(1), z['wZ'].min(1))
        est.append(np.where(wm <= W, e, np.inf)); bad.append(np.clip(1 - z['F'], 0, None)); nt += n
    est = np.concatenate(est); bad = np.concatenate(bad)
    fin = np.isfinite(est); o = np.argsort(est[fin], kind='stable')
    return est[fin][o], bad[fin][o], nt
def at_n(P, n):
    est, bad, nt = P
    if n <= 0 or n > len(est): return None
    S = bad[:n].sum(); k = int((bad[:n] > FAIL).sum()); mb = S / k if k else 1.0
    return dict(A=n / nt, P=S / n, k=k, lo=ll(k) * mb / n, hi=ul(k) * mb / n, n=n, cut=est[n - 1])
def at_y(P, Y):
    return at_n(P, int(np.ceil(Y * P[2] - 1e-9)))
def y_at(P, Pt):
    est, bad, nt = P
    c = np.cumsum(bad) / np.arange(1, len(bad) + 1)
    okn = np.flatnonzero(c <= Pt)
    return (okn[-1] + 1) / nt if len(okn) else 0.0
def y_at_ul(P, Pt):
    # largest yield whose 90% upper limit is still <= Pt
    est, bad, nt = P
    k = np.cumsum(bad > FAIL); n = np.arange(1, len(bad) + 1)
    hi = 0.5 * chi2.ppf(0.9, 2 * (k + 1)) / n
    okn = np.flatnonzero(hi <= Pt)
    return (okn[-1] + 1) / nt if len(okn) else 0.0
def fmt(r):
    if r is None: return '-'
    return '%.1e[%.0e,%.0e]k%d' % (r['P'], r['lo'], r['hi'], r['k'])
base = sys.argv[1:]
for noise in ('SI1000', 'SD6'):
    for p in ('0.0005', '0.001'):
        files = []
        for b in base:
            files += sorted(glob.glob('%s/s2k.%s.%s.s*.jsonl.bb6.npz' % (b, noise, p)))
        E = load(files)
        if not E: continue
        print('== s2k %s %s: %d chunks, n_total %d' % (noise, p, len(E), sum(n for _, n, _ in E)))
        for W in (20, 30):
            P = point(E, W)
            ys = ' '.join('Y%.2f %s' % (Y, fmt(at_y(P, Y))) for Y in (0.3, 0.2, 0.1, 0.05))
            print('  W<=%d Amax %.4f k_all %d | %s | Y(P<=1e-5) %.4f Y(P<=1e-6) %.4f | Y(UL<=1e-4) %.4f' % (W, len(P[0]) / P[2], int((P[1] > FAIL).sum()), ys, y_at(P, 1e-5), y_at(P, 1e-6), y_at_ul(P, 1e-4)))
