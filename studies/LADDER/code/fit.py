"""Fits of the ladder: yield coefficient B and infidelity exponent t, for our points and for cultivation.

    python3 fit.py <ana.json> [--cult DIR] [--out fits.json]

Yield. Y_max(p) = exp(-B p) with B fitted by least squares on -ln Y_max / p over the p grid (binomial errors), and
also with a second-order term, -ln Y = B p + C p^2.
Infidelity. At a cut of u fault units (score >= u * 10 log10(1/p) dB), every kept attempt is a trial and its failures
(1 - F > 1e-6) are Poisson counts. We fit k_i ~ Poisson(n_i * a * (p_i / 1e-3)^t) by maximum likelihood over the p
values of one design point, which uses points with k = 0 too, and give the 68% profile-likelihood interval of t.
P itself is the mean infidelity of the kept attempts, so we also fit the infidelity per failure as a constant.
Cultivation: the c3 curves of studies/ORCH/cc/sweep/cult (gap in dB, the same units), scored the same way.
"""
import glob, json, math, os, sys
import numpy as np
from scipy.optimize import minimize_scalar

FAIL = 1e-6
UCUTS = (0.0, 0.5, 1.0, 1.5, 2.0, 2.5)


PWIN = (2e-4, 2e-3)    # leading-order window of the exponent fits (set by --pwin lo,hi)


def local_slopes(p, P):
    """d ln P / d ln p between neighbouring p with P > 0."""
    out = []
    for i in range(len(p) - 1):
        if P[i] and P[i + 1] and P[i] > 0 and P[i + 1] > 0 and not (math.isnan(P[i]) or math.isnan(P[i + 1])):
            out.append(float(math.log(P[i + 1] / P[i]) / math.log(p[i + 1] / p[i])))
        else:
            out.append(None)
    return out


def poisson_fit(n, k, p, p0=1e-3):
    """MLE of (a, t) for k ~ Pois(n a (p/p0)^t) over p in PWIN. Returns t, (lo, hi) at Delta lnL = 0.5, a, the
    deviance and its degrees of freedom."""
    n, k, x = np.asarray(n, float), np.asarray(k, float), np.log(np.asarray(p, float) / p0)
    pw = np.asarray(p, float)
    ok = (n > 0) & (pw >= PWIN[0] * 0.999) & (pw <= PWIN[1] * 1.001)
    n, k, x = n[ok], k[ok], x[ok]
    if (k > 0).sum() < 2:          # an exponent needs failures at two values of p at least
        return None

    def prof(t):          # a profiled out: a = sum k / sum n e^{t x}
        m = n * np.exp(t * x)
        a = k.sum() / m.sum()
        mu = a * m
        return -(np.sum(k * np.log(np.where(mu > 0, mu, 1)) - mu)), a

    res = minimize_scalar(lambda t: prof(t)[0], bounds=(0, 12), method='bounded')
    t0, l0 = res.x, res.fun
    a0 = prof(t0)[1]
    grid = np.linspace(0, 12, 2401)
    L = np.array([prof(t)[0] for t in grid])
    inside = grid[L <= l0 + 0.5]
    mu = a0 * n * np.exp(t0 * x)
    dev = 2 * np.sum(np.where(k > 0, k * np.log(np.where(k > 0, k, 1) / mu), 0) - (k - mu))
    dof = int(len(n) - 2)
    lo, hi = float(inside.min()), float(inside.max())
    scaled = False
    if dof > 0 and dev / dof > 2:      # a single power law is rejected: widen the interval by sqrt(deviance/dof)
        s = math.sqrt(dev / dof)
        lo, hi = t0 - s * (t0 - lo), t0 + s * (hi - t0)
        scaled = True
    return dict(t=float(t0), lo=lo, hi=hi, a=float(a0), dev=float(dev), dof=dof, scaled=scaled,
                ktot=int(k.sum()), npts=int(len(n)))


YWIN = 5e-4   # first-order yield fit only up to here, where e^{-Bp} holds to 1% (census, CENSUS.md)


def yield_fit(ps, Ns, Ys):
    ps, Ns, Ys = map(lambda v: np.asarray(v, float), (ps, Ns, Ys))
    ok = (Ys > 0) & (Ys < 1) & (ps <= YWIN * 1.001)
    ps, Ns, Ys = ps[ok], Ns[ok], Ys[ok]
    nan = float('nan')
    if len(ps) == 0:
        return dict(B=nan, chi2=nan, dof=0, B2=nan, C2=nan, B2err=nan, C2err=nan, chi2_2=nan, ratio=[], p=[])
    y = -np.log(Ys)
    sig = np.sqrt((1 - Ys) / (Ns * Ys))          # error of -ln Y from binomial counts
    w = 1 / sig ** 2
    B1 = float(np.sum(w * y * ps) / np.sum(w * ps * ps))
    chi1 = float(np.sum(w * (y - B1 * ps) ** 2))
    if len(ps) < 3:
        return dict(B=B1, chi2=chi1, dof=int(len(ps) - 1), B2=nan, C2=nan, B2err=nan, C2err=nan, chi2_2=nan,
                    ratio=[float(v) for v in (y / ps)], p=[float(v) for v in ps])
    X = np.stack([ps, ps ** 2], 1)
    W = np.diag(w)
    cov = np.linalg.inv(X.T @ W @ X)
    BC = cov @ X.T @ W @ y
    chi2 = float(np.sum(w * (y - X @ BC) ** 2))
    return dict(B=B1, chi2=chi1, dof=int(len(ps) - 1), B2=float(BC[0]), C2=float(BC[1]),
                B2err=float(math.sqrt(cov[0, 0])), C2err=float(math.sqrt(cov[1, 1])), chi2_2=chi2,
                ratio=[float(v) for v in (y / ps)], p=[float(v) for v in ps])


CWIN = (5e-4, 2e-3)    # window of the second-order yield fit with B held at its census value
PMAX = {'o9c33': 1e-3}  # the LiftGap2 overflow (more than 18 fired detectors in a sector) takes most of the 9x9 yield
                        # at cuts above 1e-3, so its exponent fits stop there


def c_fit(ps, Ns, Ys, B):
    """C in -ln Y = B p + C p^2 with B fixed (census), weighted least squares over CWIN, error scaled by
    sqrt(chi2/ndf) when that exceeds 1."""
    ps, Ns, Ys = map(lambda v: np.asarray(v, float), (ps, Ns, Ys))
    ok = (Ys > 0) & (Ys < 1) & (ps >= CWIN[0] * 0.999) & (ps <= CWIN[1] * 1.001)
    ps, Ns, Ys = ps[ok], Ns[ok], Ys[ok]
    if len(ps) == 0:
        return None
    y = (-np.log(Ys) - B * ps) / ps ** 2
    sig = np.sqrt((1 - Ys) / (Ns * Ys)) / ps ** 2
    w = 1 / sig ** 2
    C = float(np.sum(w * y) / np.sum(w))
    err = float(1 / math.sqrt(np.sum(w)))
    chi2 = float(np.sum(w * (y - C) ** 2))
    ndf = len(ps) - 1
    scale = math.sqrt(chi2 / ndf) if ndf > 0 and chi2 > ndf else 1.0
    dev = [float(v) for v in (np.exp(-B * ps) / Ys - 1)]      # e^{-Bp} against the measured yield
    out = dict(B=B, C=C, Cerr=err * scale, chi2=chi2, ndf=ndf, p=[float(v) for v in ps], dev_first_order=dev,
               window=list(CWIN), Ci=[float(v) for v in y], Cierr=[float(v) for v in sig])
    if len(ps) >= 3:     # with a cubic term: (-ln Y - B p)/p^2 = C + D p
        X = np.stack([np.ones_like(ps), ps], 1)
        cov = np.linalg.inv(X.T @ np.diag(w) @ X)
        cd = cov @ X.T @ np.diag(w) @ y
        out.update(C3=float(cd[0]), C3err=float(math.sqrt(cov[0, 0])), D3=float(cd[1]), D3err=float(math.sqrt(cov[1, 1])),
                   chi2_3=float(np.sum(w * (y - X @ cd) ** 2)))
    return out


def census_B(name, noise):
    f = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), 'census', 'res',
                     '%s_%s.json' % (name, noise))
    return json.load(open(f))['B'] if os.path.exists(f) else None


def ours(ana):
    global PWIN
    pts = {}
    for key, r in ana.items():
        pts.setdefault((r['name'], r['noise']), []).append(r)
    out = {}
    pw0 = PWIN
    for (name, noise), rows in sorted(pts.items()):
        rows.sort(key=lambda r: r['p'])
        PWIN = (pw0[0], min(pw0[1], PMAX.get(name, 1)))
        e = dict(name=name, noise=noise, p=[r['p'] for r in rows], N=[r['N'] for r in rows],
                 Ymax=[r['db'][0]['Y'] for r in rows], cuts={}, pwin=list(PWIN))
        e['yield'] = yield_fit(e['p'], e['N'], e['Ymax'])
        e['Bcensus'] = census_B(name, noise)
        if e['Bcensus']:
            e['cfit'] = c_fit(e['p'], e['N'], e['Ymax'], e['Bcensus'])
        for j, u in enumerate((0.5, 1, 1.5, 2, 2.5, 3)):
            n = [r['units'][j]['n'] for r in rows]; k = [r['units'][j]['k'] for r in rows]
            P = [r['units'][j]['P'] for r in rows]
            e['cuts']['%g' % u] = dict(n=n, k=k, P=P, Y=[r['units'][j]['Y'] for r in rows], fit=poisson_fit(n, k, e['p']),
                                       kq=[r['units'][j].get('kq', 0) for r in rows],
                                       k0=[r['units'][j].get('k0', 0) for r in rows],
                                       kh=[r['units'][j].get('kh', 0) for r in rows])
        n = [r['db'][0]['n'] for r in rows]; k = [r['db'][0]['k'] for r in rows]
        e['cuts']['0'] = dict(n=n, k=k, P=[r['db'][0]['P'] for r in rows], Y=e['Ymax'], fit=poisson_fit(n, k, e['p']))
        out['%s_%s' % (name, noise)] = e
    PWIN = pw0
    return out


def cult(d):
    out = {}
    for f in sorted(glob.glob(d + '/c3_*_d*_p*.json')):
        s = json.load(open(f))
        noise = {'uniform': 'SD6'}.get(s['meta']['noise'], s['meta']['noise'])
        p, d1 = float(s['meta']['p']), int(s['meta']['d1'])
        if not 1e-4 <= p <= 1e-2:
            continue
        b = np.array(s['bins'], float)
        if not len(b):
            continue
        g = b[:, 0] * s['W']
        unit = 10 * math.log10(1 / p)
        e = out.setdefault('cult_d%d_%s' % (d1, noise), dict(name='cult_d%d' % d1, noise=noise, p=[], N=[], Ymax=[], cuts={}))
        e['p'].append(p); e['N'].append(s['n_total']); e['Ymax'].append(b[:, 1].sum() / s['n_total'])
        for u in UCUTS + (3.0,):
            acc = g >= u * unit
            n, k, sb = b[acc, 1].sum(), b[acc, 2].sum(), b[acc, 3].sum()
            c = e['cuts'].setdefault('%g' % u, dict(n=[], k=[], P=[], Y=[]))
            c['n'].append(float(n)); c['k'].append(float(k)); c['P'].append(float(sb / n) if n else float('nan'))
            c['Y'].append(float(n / s['n_total']))
    for e in out.values():
        o = np.argsort(e['p'])
        for key in ('p', 'N', 'Ymax'):
            e[key] = [e[key][i] for i in o]
        for c in e['cuts'].values():
            for key in ('n', 'k', 'P', 'Y'):
                c[key] = [c[key][i] for i in o]
            c['fit'] = poisson_fit(c['n'], c['k'], e['p'])
        e['yield'] = yield_fit(e['p'], e['N'], e['Ymax'])
        e['pwin'] = list(PWIN)
    return out


def main():
    global PWIN
    a = sys.argv[1:]
    if '--pwin' in a:
        PWIN = tuple(float(v) for v in a[a.index('--pwin') + 1].split(','))
    cdir = a[a.index('--cult') + 1] if '--cult' in a else None
    outf = a[a.index('--out') + 1] if '--out' in a else None
    res = ours(json.load(open(a[0])))
    if cdir:
        res.update(cult(cdir))
    for key, e in res.items():
        y = e['yield']
        print('== %-22s p %s' % (key, ' '.join('%.0e' % p for p in e['p'])))
        print('   Ymax %s' % ' '.join('%.4f' % v for v in e['Ymax']))
        print('   B = %.0f (chi2 %.1f / %d)   B2 = %.0f +- %.0f, C2 = %.3g +- %.2g   -lnY/p: %s' % (
            y['B'], y['chi2'], y['dof'], y['B2'], y['B2err'], y['C2'], y['C2err'], ' '.join('%.0f' % v for v in y['ratio'])))
        cf = e.get('cfit')
        if cf:
            print('   census B = %.1f, C = %.0f +- %.0f (chi2 %.1f / %d over %g..%g), e^-Bp / Y - 1: %s' % (
                cf['B'], cf['C'], cf['Cerr'], cf['chi2'], cf['ndf'], cf['window'][0], cf['window'][1],
                ' '.join('%+.2f%%' % (100 * v) for v in cf['dev_first_order'])))
        for u, c in sorted(e['cuts'].items(), key=lambda kv: float(kv[0])):
            f = c.get('fit')
            c['slopes'] = local_slopes(e['p'], [P if k_ else None for P, k_ in zip(c['P'], c['k'])])
            fs = ('t = %.2f [%.2f, %.2f], dev %.1f/%d, k %d' % (f['t'], f['lo'], f['hi'], f['dev'], f['dof'], f['ktot'])) if f else 'no fit'
            print('   u=%-4s k %s | P %s | %s | local %s' % (u, ' '.join('%d' % v for v in c['k']),
                  ' '.join(('%.1e' % P) if (k_ and P == P) else '-' for P, k_ in zip(c['P'], c['k'])), fs,
                  ' '.join('%.1f' % s if s is not None else '-' for s in c['slopes'])))
    if outf:
        json.dump(res, open(outf, 'w'), indent=1)


if __name__ == '__main__':
    main()
