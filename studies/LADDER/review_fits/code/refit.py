"""Independent refits of the LADDER claims from the frozen snapshot (review_fits/snapshot) and our chunk rebuild
(review_fits/res/rebuild.json). Own code throughout: nothing is imported from studies/LADDER/code."""
import json, math, sys
import numpy as np
from scipy import optimize, stats

L = '@QCAT_ROOT@/studies/LADDER'
SNAP = L + '/review_fits/snapshot'
RES = L + '/review_fits/res'
F = json.load(open(SNAP + '/fits.json'))
A = json.load(open(SNAP + '/ana.json'))
R = json.load(open(RES + '/rebuild.json'))['cells']
UC = (0.5, 1, 1.5, 2, 2.5, 3, 4, 5)
RNG = np.random.default_rng(20261025)
OUTJ = {}


def P(*a):
    print(*a); sys.stdout.flush()


# ------------------------------------------------------------------ Poisson power law
def nll_t(t, n, k, x):
    m = n * np.exp(t * x)
    a = k.sum() / m.sum()
    mu = a * m
    return float(np.sum(mu - np.where(k > 0, k * np.log(mu), 0))), a


def powfit(n, k, p, interval=True):
    n, k, p = (np.asarray(v, float) for v in (n, k, p))
    ok = n > 0
    n, k, p = n[ok], k[ok], p[ok]
    x = np.log(p / 1e-3)
    if k.sum() == 0:
        return None
    r = optimize.minimize_scalar(lambda t: nll_t(t, n, k, x)[0], bounds=(-10, 30), method='bounded',
                                 options=dict(xatol=1e-7))
    t0 = r.x; l0, a0 = nll_t(t0, n, k, x)
    mu = a0 * n * np.exp(t0 * x)
    dev = float(2 * np.sum(np.where(k > 0, k * np.log(np.where(k > 0, k, 1) / mu), 0) - (k - mu)))
    out = dict(t=float(t0), a=float(a0), nll=l0, dev=dev, dof=int(len(n) - 2), ktot=int(k.sum()), npts=int(len(n)),
               kpos=int((k > 0).sum()))
    if interval:
        f = lambda t: nll_t(t, n, k, x)[0] - l0 - 0.5
        lo = optimize.brentq(f, t0 - 40, t0) if f(t0 - 40) > 0 else -np.inf
        hi = optimize.brentq(f, t0, t0 + 40) if f(t0 + 40) > 0 else np.inf
        out.update(lo=float(lo), hi=float(hi))
    return out


def gof_boot(n, k, p, fit, B=2000):
    n, k, p = (np.asarray(v, float) for v in (n, k, p))
    ok = n > 0; n, k, p = n[ok], k[ok], p[ok]
    mu = fit['a'] * n * np.exp(fit['t'] * np.log(p / 1e-3))
    devs = []
    for _ in range(B):
        ks = RNG.poisson(mu)
        if ks.sum() == 0:
            continue
        f = powfit(n, ks, p, interval=False)
        devs.append(f['dev'])
    devs = np.array(devs)
    return float((devs >= fit['dev']).mean())


def coverage(n, k, p, fit, B=600):
    """Parametric bootstrap: how often the Delta lnL = 0.5 interval holds the true t, and how often fit.py would
    return no fit (failures at fewer than two p)."""
    n, k, p = (np.asarray(v, float) for v in (n, k, p))
    ok = n > 0; n, k, p = n[ok], k[ok], p[ok]
    mu = fit['a'] * n * np.exp(fit['t'] * np.log(p / 1e-3))
    cov = nofit = tot = 0
    widths = []
    for _ in range(B):
        ks = RNG.poisson(mu)
        if (ks > 0).sum() < 2:
            nofit += 1; continue
        f = powfit(n, ks, p)
        tot += 1
        cov += (f['lo'] <= fit['t'] <= f['hi'])
        widths.append(f['hi'] - f['lo'])
    return dict(coverage=cov / tot if tot else None, nofit=nofit / B, med_width=float(np.median(widths)) if widths else None)


def twoterm(n, k, p, m1, m2):
    """k ~ Pois(n (A1 x^m1 + A2 x^m2)), x = p/1e-3, A1, A2 >= 0. Profile the scale, scan the mixing fraction."""
    n, k, p = (np.asarray(v, float) for v in (n, k, p))
    ok = n > 0; n, k, p = n[ok], k[ok], p[ok]
    x = p / 1e-3

    def nll_f(f):
        sh = f * x ** m1 + (1 - f) * x ** m2
        m = n * sh
        S = k.sum() / m.sum()
        mu = S * m
        return float(np.sum(mu - np.where(k > 0, k * np.log(mu), 0))), S

    grid = np.linspace(0, 1, 2001)
    vals = [nll_f(f)[0] for f in grid]
    i = int(np.argmin(vals))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    r = optimize.minimize_scalar(lambda f: nll_f(f)[0], bounds=(lo, hi), method='bounded')
    f = r.x if r.fun < vals[i] else grid[i]
    l, S = nll_f(f)
    mu = S * n * (f * x ** m1 + (1 - f) * x ** m2)
    dev = float(2 * np.sum(np.where(k > 0, k * np.log(np.where(k > 0, k, 1) / mu), 0) - (k - mu)))
    return dict(m=(m1, m2), A1=float(S * f), A2=float(S * (1 - f)), nll=l, dev=dev,
                share_m1_at_1e3=float(f / (f + (1 - f))) if True else None)


def quadfit(n, k, p):
    """log mu = log n + c0 + t x + kappa x^2, x = ln(p/1e-3): the curvature test."""
    n, k, p = (np.asarray(v, float) for v in (n, k, p))
    ok = n > 0; n, k, p = n[ok], k[ok], p[ok]
    x = np.log(p / 1e-3)

    def nll(th):
        mu = n * np.exp(th[0] + th[1] * x + th[2] * x * x)
        return float(np.sum(mu - k * np.log(mu)))
    best = None
    for kap in (-1, -0.3, 0, 0.3, 1):
        r = optimize.minimize(nll, [math.log(max(k.sum(), 1) / n.sum()), 3, kap], method='Nelder-Mead',
                              options=dict(xatol=1e-8, fatol=1e-10, maxiter=20000, maxfev=40000))
        if best is None or r.fun < best.fun:
            best = r
    th = best.x
    mu = n * np.exp(th[0] + th[1] * x + th[2] * x * x)
    dev = float(2 * np.sum(np.where(k > 0, k * np.log(np.where(k > 0, k, 1) / mu), 0) - (k - mu)))
    return dict(t_at_1e3=float(th[1]), kappa=float(th[2]), dev=dev)


def slopes(n, k, p):
    out = []
    for i in range(len(p) - 1):
        if k[i] > 0 and k[i + 1] > 0 and n[i] > 0 and n[i + 1] > 0:
            lr = math.log(p[i + 1] / p[i])
            s = math.log((k[i + 1] / n[i + 1]) / (k[i] / n[i])) / lr
            e = math.sqrt(1 / k[i] + 1 / k[i + 1]) / lr
            out.append((p[i], p[i + 1], s, e, int(k[i]), int(k[i + 1])))
        else:
            out.append((p[i], p[i + 1], None, None, int(k[i]), int(k[i + 1])))
    return out


def window(e, lo, hi):
    idx = [i for i, pp in enumerate(e['p']) if lo * 0.999 <= pp <= hi * 1.001]
    return idx


# ================================================================== 2. exponents
P('=' * 30, 'CHECK 2: exponent fits')
ex = {}
for key in sorted(F):
    e = F[key]
    for u in ('1', '1.5', '2'):
        c = e['cuts'].get(u)
        if not c:
            continue
        pw = e.get('pwin') or [2e-4, 2e-3]
        idx = window(e, *pw)
        n = [c['n'][i] for i in idx]; k = [c['k'][i] for i in idx]; p = [e['p'][i] for i in idx]
        if sum(1 for v in k if v > 0) < 2:
            mine = None
        else:
            mine = powfit(n, k, p)
        theirs = c.get('fit')
        ex[(key, u)] = (mine, theirs, sum(k), sum(c['k']))
        if mine or theirs:
            P('%-18s u=%-3s ours(fit.py) %s | mine t=%s [%s, %s] dev %s/%s  k_window %d k_all_p %d' % (
                key, u, ('%.3f [%.3f, %.3f] dev %.2f/%d k %d' % (theirs['t'], theirs['lo'], theirs['hi'], theirs['dev'],
                                                                    theirs['dof'], theirs['ktot'])) if theirs else 'none',
                *(('%.3f' % mine['t'], '%.3f' % mine['lo'], '%.3f' % mine['hi'], '%.2f' % mine['dev'], mine['dof'])
                  if mine else ('-',) * 5), sum(k), sum(c['k'])))

P('\n--- detailed checks at u=1 (and u=2 for o7c33, o5c33)')
DET = [('o5c33_SD6', '1'), ('o7c33_SD6', '1'), ('o9c33_SD6', '1'), ('cult_d3_SD6', '1'), ('cult_d5_SD6', '1'),
       ('o5c33_SD6', '2'), ('o7c33_SD6', '2'), ('o5c33_SD6', '1.5'), ('o7c33_SD6', '1.5'), ('o7c53_SD6', '1'),
       ('o7c53_g5_SD6', '1'), ('o7c35_SD6', '1'), ('cult_d3_SD6', '2'), ('cult_d5_SD6', '2')]
det = {}
for key, u in DET:
    e = F[key]; c = e['cuts'][u]
    pw = e.get('pwin') or [2e-4, 2e-3]
    idx = window(e, *pw)
    n = np.array([c['n'][i] for i in idx], float); k = np.array([c['k'][i] for i in idx], float)
    p = np.array([e['p'][i] for i in idx], float)
    f = powfit(n, k, p)
    gp = gof_boot(n, k, p, f, 1000)
    cv = coverage(n, k, p, f, 400)
    t23 = twoterm(n, k, p, 2, 3); t34 = twoterm(n, k, p, 3, 4); t24 = twoterm(n, k, p, 2, 4)
    q = quadfit(n, k, p)
    lr = f['dev'] - q['dev']
    allp = np.array(e['p'], float); alln = np.array(c['n'], float); allk = np.array(c['k'], float)
    sl = slopes(alln, allk, allp)
    # window variants
    var = {}
    for lo, hi in ((5e-4, 2e-3), (2e-4, 1e-3), (2e-4, 3e-3), (1e-4, 2e-3)):
        ii = window(e, lo, hi)
        nn = [c['n'][i] for i in ii]; kk = [c['k'][i] for i in ii]; pp = [e['p'][i] for i in ii]
        if sum(1 for v in kk if v > 0) >= 2:
            fv = powfit(nn, kk, pp)
            var['%g-%g' % (lo, hi)] = (round(fv['t'], 3), round(fv['lo'], 3), round(fv['hi'], 3), fv['ktot'])
    # infidelity per failure (constant?)
    mif = []
    for i, pp in enumerate(e['p']):
        if c['k'][i] > 0 and c['P'][i] == c['P'][i]:
            mif.append((pp, c['P'][i] * c['n'][i] / c['k'][i], int(c['k'][i])))
    det[key + '_u' + u] = dict(fit=f, gof_p=gp, cov=cv, two23=t23, two34=t34, two24=t24, quad=q, LR_curv=lr,
                               LR_curv_p=float(stats.chi2.sf(max(lr, 0), 1)) if f['dof'] >= 1 else None,
                               slopes=sl, windows=var, infid_per_fail=mif,
                               n=n.tolist(), k=k.tolist(), p=p.tolist())
    P('\n## %s u=%s  window %s  n %s  k %s' % (key, u, pw, [int(v) for v in n], [int(v) for v in k]))
    P('   t = %.3f [%.3f, %.3f]  dev %.2f / %d  bootstrap GOF p = %.3f  coverage of 68%% interval %.2f (no-fit %.2f), median width %.2f'
      % (f['t'], f['lo'], f['hi'], f['dev'], f['dof'], gp, cv['coverage'] or -1, cv['nofit'], cv['med_width'] or -1))
    P('   power law nll %.3f | A2 p^2 + A3 p^3: nll %.3f (dlnL %+.2f) A2 %.3g A3 %.3g | A3 p^3 + A4 p^4: nll %.3f (dlnL %+.2f) A3 %.3g A4 %.3g | A2+A4: dlnL %+.2f'
      % (f['nll'], t23['nll'], f['nll'] - t23['nll'], t23['A1'], t23['A2'], t34['nll'], f['nll'] - t34['nll'], t34['A1'],
         t34['A2'], f['nll'] - t24['nll']))
    P('   curvature: kappa %.3f, LR %.2f (p %.3g)' % (q['kappa'], lr, det[key + '_u' + u]['LR_curv_p'] or -1))
    P('   local slopes: ' + '  '.join('%g-%g: %s (k %d,%d)' % (a, b, ('%.2f+-%.2f' % (s, er)) if s is not None else '-', k1, k2)
                                      for a, b, s, er, k1, k2 in sl))
    P('   windows: %s' % var)
    P('   mean infidelity per failure: ' + '  '.join('%g: %.3f (k %d)' % m for m in mif))

# infidelity-weighted slope against count slope from the rebuild (o5c33, o7c33, o9c33 SD6)
P('\n--- mean infidelity per failure from the rebuild, with errors, and P-slope against k-slope (u=1)')
pinf = {}
for nm in ('o5c33', 'o7c33', 'o9c33', 'o5c33_ce'):
    rows = []
    for ps in ('0.0002', '0.0005', '0.001', '0.002', '0.003'):
        c = R.get('%s_SD6_%s' % (nm, ps))
        if not c:
            continue
        for u in ('1', '2'):
            r = c['rows'][u]
            if r['k'] > 0:
                fl = [x for x in c['fails'] if x[0] >= r['G']]
                inf = np.array([1 - x[3] for x in fl])
                rows.append((u, float(ps), r['k'], float(inf.mean()), float(inf.std(ddof=1) / math.sqrt(len(inf))) if len(inf) > 1 else None,
                             r['kq'], r['kh'], r['k0'], r['S'], r['S2'], r['n']))
    pinf[nm] = rows
    for u in ('1', '2'):
        P('   %s u=%s: ' % (nm, u) + '  '.join('%g: k %d, mean %.3f+-%s (F=1/4 %d, 1/2 %d, 0 %d)' % (
            r[1], r[2], r[3], ('%.3f' % r[4]) if r[4] else '-', r[5], r[6], r[7]) for r in rows if r[0] == u))
    # P-slope: WLS on ln P with compound-Poisson errors sqrt(S2)/S over 2e-4..2e-3 (o9c33 to 1e-3)
    pmax = 1e-3 if nm == 'o9c33' else 2e-3
    rr = [r for r in rows if r[0] == '1' and r[1] <= pmax * 1.001 and r[1] >= 2e-4]
    if len(rr) >= 2:
        x = np.log(np.array([r[1] for r in rr]) / 1e-3)
        y = np.log(np.array([r[8] / r[10] for r in rr]))
        s = np.sqrt(np.array([r[9] for r in rr])) / np.array([r[8] for r in rr])
        w = 1 / s ** 2
        X = np.stack([np.ones_like(x), x], 1)
        cov = np.linalg.inv(X.T @ (w[:, None] * X))
        b = cov @ X.T @ (w * y)
        P('   %s u=1 slope of P (WLS on ln P, compound-Poisson errors): %.3f +- %.3f' % (nm, b[1], math.sqrt(cov[1, 1])))
OUTJ['infid'] = pinf
OUTJ['det'] = det


# ================================================================== 3. yield
P('\n' + '=' * 30, 'CHECK 3: yield C with B fixed at the census value')
yres = {}
for key in ('o7c33_SD6', 'o9c33_SD6', 'o7c33_SI1000', 'o9c33_SI1000', 'o5c33_SD6', 'o5c33_SI1000', 'o5c33_ce_SD6',
            'o7c35_SD6', 'o7c53_SD6', 'o7c53_g5_SD6', 'o7c35_SI1000', 'o7c53_SI1000', 'o7c53_g5_SI1000'):
    e = F[key]
    B = e['Bcensus']
    p = np.array(e['p']); N = np.array(e['N'], float); Y = np.array(e['Ymax'])
    sel = (p >= 5e-4 * 0.999) & (p <= 2e-3 * 1.001)
    ps, Ns, Ys = p[sel], N[sel], Y[sel]
    y = -np.log(Ys) - B * ps
    sy = np.sqrt((1 - Ys) / (Ns * Ys))
    Ci = y / ps ** 2; sCi = sy / ps ** 2
    w = 1 / sCi ** 2
    C = float(np.sum(w * Ci) / np.sum(w)); eC = float(1 / math.sqrt(np.sum(w)))
    chi2 = float(np.sum(w * (Ci - C) ** 2)); ndf = len(ps) - 1
    pchi = float(stats.chi2.sf(chi2, ndf))
    scale = max(1, math.sqrt(chi2 / ndf))
    dCdB = float(-np.sum(w / ps) / np.sum(w))
    # C and D with B fixed
    X = np.stack([ps ** 2, ps ** 3], 1); W = 1 / sy ** 2
    cov = np.linalg.inv(X.T @ (W[:, None] * X)); CD = cov @ X.T @ (W * y)
    chi2CD = float(np.sum(W * (y - X @ CD) ** 2))
    # B and C free over 2e-4..2e-3
    sel2 = (p >= 2e-4 * 0.999) & (p <= 2e-3 * 1.001)
    p2, N2, Y2 = p[sel2], N[sel2], Y[sel2]
    y2 = -np.log(Y2); s2 = np.sqrt((1 - Y2) / (N2 * Y2)); W2 = 1 / s2 ** 2
    X2 = np.stack([p2, p2 ** 2], 1); cov2 = np.linalg.inv(X2.T @ (W2[:, None] * X2)); BC = cov2 @ X2.T @ (W2 * y2)
    chiBC = float(np.sum(W2 * (y2 - X2 @ BC) ** 2))
    X3 = np.stack([p2, p2 ** 2, p2 ** 3], 1); cov3 = np.linalg.inv(X3.T @ (W2[:, None] * X3)); BCD = cov3 @ X3.T @ (W2 * y2)
    chiBCD = float(np.sum(W2 * (y2 - X3 @ BCD) ** 2))
    theirs = e.get('cfit') or {}
    yres[key] = dict(B=B, C=C, eC_stat=eC, eC_scaled=eC * scale, chi2=chi2, ndf=ndf, p_chi2=pchi,
                     Ci=[(float(a), float(b), float(c)) for a, b, c in zip(ps, Ci, sCi)], dCdB=dCdB,
                     CD=[float(CD[0]), float(CD[1])], eCD=[float(math.sqrt(cov[0, 0])), float(math.sqrt(cov[1, 1]))], chi2CD=chi2CD,
                     BCfree=[float(BC[0]), float(BC[1])], eBC=[float(math.sqrt(cov2[0, 0])), float(math.sqrt(cov2[1, 1]))],
                     chiBC=chiBC, ndfBC=int(len(p2) - 2),
                     BCDfree=[float(v) for v in BCD], eBCD=[float(math.sqrt(cov3[i, i])) for i in range(3)], chiBCD=chiBCD,
                     theirs=dict(C=theirs.get('C'), Cerr=theirs.get('Cerr'), chi2=theirs.get('chi2')))
    P('%-16s B %.1f | ours C %.0f +- %.0f chi2 %.1f | mine C %.0f +- %.0f (stat) +- %.0f (scaled) chi2 %.2f/%d p=%.2g | per p: %s | dC/dB %.0f'
      % (key, B, theirs.get('C', float('nan')), theirs.get('Cerr', float('nan')), theirs.get('chi2', float('nan')), C, eC,
         eC * scale, chi2, ndf, pchi, ' '.join('%g: %.0f+-%.0f' % t for t in yres[key]['Ci']), dCdB))
    P('                 B fixed, C+D p^3: C %.0f +- %.0f, D %.3g +- %.2g (chi2 %.2f/%d) | B,C free 2e-4..2e-3: B %.1f +- %.1f, C %.0f +- %.0f chi2 %.1f/%d | B,C,D free: B %.1f +- %.1f C %.0f +- %.0f'
      % (CD[0], math.sqrt(cov[0, 0]), CD[1], math.sqrt(cov[1, 1]), chi2CD, ndf - 1, BC[0], math.sqrt(cov2[0, 0]), BC[1],
         math.sqrt(cov2[1, 1]), chiBC, len(p2) - 2, BCD[0], math.sqrt(cov3[0, 0]), BCD[1], math.sqrt(cov3[1, 1])))
OUTJ['yield'] = yres
# chunk dispersion of the kept fraction (is the binomial error right?)
P('\n--- chunk-to-chunk dispersion of the kept count against binomial (chi2 / dof)')
disp = {k: (v['disp_chi2'], v['disp_dof'], float(stats.chi2.sf(v['disp_chi2'], v['disp_dof'])) if v['disp_dof'] > 0 else None)
        for k, v in R.items()}
for k, v in disp.items():
    P('   %-22s %.1f / %d  p=%s' % (k, v[0] or 0, v[1], ('%.3f' % v[2]) if v[2] is not None else '-'))
tot = sum(v[0] or 0 for v in disp.values()); dof = sum(v[1] for v in disp.values())
P('   all cells: %.1f / %d  p=%.3f' % (tot, dof, stats.chi2.sf(tot, dof)))
OUTJ['disp'] = disp


# ================================================================== 4. catalyst readout test
P('\n' + '=' * 30, 'CHECK 4: o5c33 against o5c33_ce')
U2 = UC.index(2)
ct = {}
for uu in (0, 1, 1.5, 2, 2.5):
    rows = []
    for p in (2e-4, 5e-4, 1e-3, 2e-3):
        a = A.get('o5c33_SD6_%g' % p); b = A.get('o5c33_ce_SD6_%g' % p)
        ca, cb = (a['db'][0], b['db'][0]) if uu == 0 else (a['units'][UC.index(uu)], b['units'][UC.index(uu)])
        rows.append(dict(p=p, Na=a['N'], Nb=b['N'], na=ca['n'], nb=cb['n'], ka=ca['k'], kb=cb['k'], kha=ca['kh'], khb=cb['kh'],
                         Ya=a['db'][0]['Y'], Yb=b['db'][0]['Y']))
    exp_kept = sum(r['ka'] * r['nb'] / r['na'] for r in rows)
    exp_att = sum(r['ka'] * r['Nb'] / r['Na'] for r in rows)
    kb = sum(r['kb'] for r in rows); ka = sum(r['ka'] for r in rows)
    p_stated = float(stats.poisson.cdf(kb, exp_kept))
    # conditional exact test, stratified by p: given k_a + k_b per stratum, k_b ~ Bin(., n_b/(n_a+n_b)) under equal rates.
    # Probability of a total k_b at least as small as observed, by convolution of the per-stratum binomials.
    def cond_p(nkey_a, nkey_b, ka_key='ka', kb_key='kb', rho=1.0):
        if sum(r[ka_key] + r[kb_key] for r in rows) > 2500:      # normal approximation for large counts
            mean = var = 0.0
            for r in rows:
                m = r[ka_key] + r[kb_key]; q = rho * r[nkey_b] / (r[nkey_a] + rho * r[nkey_b])
                mean += m * q; var += m * q * (1 - q)
            return float(stats.norm.cdf((sum(r[kb_key] for r in rows) + 0.5 - mean) / math.sqrt(var)))
        dist = np.array([1.0])
        for r in rows:
            m = r[ka_key] + r[kb_key]
            q = rho * r[nkey_b] / (r[nkey_a] + rho * r[nkey_b])
            pm = stats.binom.pmf(np.arange(m + 1), m, q)
            dist = np.convolve(dist, pm)
        obs = sum(r[kb_key] for r in rows)
        return float(dist[:obs + 1].sum())
    pc_kept = cond_p('na', 'nb'); pc_att = cond_p('Na', 'Nb')
    pc_half = cond_p('na', 'nb', 'kha', 'khb')
    # 90% upper limit on the common rate ratio rho (ce over o5c33), conditional likelihood
    def ul(nkey_a, nkey_b):
        f = lambda lr: cond_p(nkey_a, nkey_b, rho=math.exp(lr)) - 0.10
        return math.exp(optimize.brentq(f, -12, 5)) if f(-12) > 0 and f(5) < 0 else None
    ct[uu] = dict(rows=rows, ka=ka, kb=kb, exp_kept=exp_kept, exp_att=exp_att, p_stated=p_stated,
                  p_cond_kept=pc_kept, p_cond_att=pc_att, p_cond_half=pc_half, ul90_kept=ul('na', 'nb'),
                  ul90_att=ul('Na', 'Nb'), kha=sum(r['kha'] for r in rows), khb=sum(r['khb'] for r in rows))
    ct[uu]['exp_half_kept'] = sum(r['kha'] * r['nb'] / r['na'] for r in rows)
    P('   expected F=1/2 in ce per kept: %.1f' % ct[uu]['exp_half_kept'])
    P('u>=%g: o5c33 k %d (F=1/2 %d), ce k %d (F=1/2 %d) | expected per kept %.1f -> Poisson Pr[<=k] %.2g | conditional exact, per kept: %.2g, per attempt: %.2g (expected per attempt %.1f), F=1/2 only: %.2g | 90%% UL on rate ratio: per kept %s, per attempt %s'
      % (uu, ka, ct[uu]['kha'], kb, ct[uu]['khb'], exp_kept, p_stated, pc_kept, pc_att, exp_att, pc_half,
         ('%.3f' % ct[uu]['ul90_kept']) if ct[uu]['ul90_kept'] else '-', ('%.3f' % ct[uu]['ul90_att']) if ct[uu]['ul90_att'] else '-'))
    if uu == 2:
        for r in rows:
            P('   p %g: N %d/%d  Ymax %.4f/%.4f  kept(u>=2)/kept(0) %.4f/%.4f  k %d/%d' % (
                r['p'], r['Na'], r['Nb'], r['Ya'], r['Yb'], r['na'] / (r['Na'] * r['Ya']), r['nb'] / (r['Nb'] * r['Yb']), r['ka'], r['kb']))

# equal-kept-fraction comparison: cut o5c33_ce so that it keeps the same fraction of its kept attempts as o5c33 at u>=2
P('\n--- matched cut: o5c33_ce cut at the score that keeps the same share of its kept attempts as o5c33 at u>=2')
EDG = np.arange(0, 130.0001, 0.01)
mrows = []
for ps in ('0.0002', '0.0005', '0.001', '0.002'):
    a = R['o5c33_SD6_' + ps]; b = R['o5c33_ce_SD6_' + ps]
    p = float(ps); G = 2 * 10 * math.log10(1 / p)
    fa = a['rows']['2']['n'] / a['kept']
    hb = np.array(b['hist_kept'], float)
    cum = np.cumsum(hb[::-1])[::-1] / hb.sum()            # share of kept with g >= EDG[i]
    i = int(np.argmin(np.abs(cum - fa)))
    Gb = EDG[i]
    nb = int(np.sum(hb[i:]))
    kb = sum(1 for x in b['fails'] if x[0] >= Gb)
    khb = sum(1 for x in b['fails'] if x[0] >= Gb and abs(x[3] - 0.5) < 1e-6)
    ka = a['rows']['2']['k']; na = a['rows']['2']['n']
    mrows.append(dict(p=p, G=G, Gb=float(Gb), fa=fa, fb=float(cum[i]), na=na, nb=nb, ka=ka, kb=kb, khb=khb))
    P('   p %s: o5c33 cut %.1f dB keeps %.3f of kept, k %d | ce matched cut %.2f dB keeps %.3f, n %d, k %d (F=1/2 %d), expected %.1f'
      % (ps, G, fa, ka, Gb, cum[i], nb, kb, khb, ka * nb / na))
exp_m = sum(r['ka'] * r['nb'] / r['na'] for r in mrows); kbm = sum(r['kb'] for r in mrows)
dist = np.array([1.0])
for r in mrows:
    m = r['ka'] + r['kb']; q = r['nb'] / (r['na'] + r['nb'])
    dist = np.convolve(dist, stats.binom.pmf(np.arange(m + 1), m, q))
P('   matched: ce k %d, expected %.1f, conditional exact Pr[<=k] %.2g' % (kbm, exp_m, dist[:kbm + 1].sum()))
# score-blind band g >= 85 dB
sb = []
for ps in ('0.0002', '0.0005', '0.001', '0.002'):
    a = R['o5c33_SD6_' + ps]; b = R['o5c33_ce_SD6_' + ps]
    ga, gb = a['gmax'] - 1.0, b['gmax'] - 1.0        # each design's own cap band: within 1 dB of its highest score
    ia, ib = int(math.floor(ga / 0.01)), int(math.floor(gb / 0.01))
    na = int(np.sum(np.array(a['hist_kept'])[ia:])); nb = int(np.sum(np.array(b['hist_kept'])[ib:]))
    ka = sum(1 for x in a['fails'] if x[0] >= ia * 0.01); kb = sum(1 for x in b['fails'] if x[0] >= ib * 0.01)
    kha = sum(1 for x in a['fails'] if x[0] >= ia * 0.01 and abs(x[3] - .5) < 1e-6)
    sb.append(dict(p=float(ps), na=na, nb=nb, ka=ka, kb=kb, kha=kha, gmax_a=a['gmax'], gmax_b=b['gmax']))
P('   max score per cell (o5c33, ce): ' + '  '.join('%g: %.1f, %.1f' % (r['p'], r['gmax_a'], r['gmax_b']) for r in sb))
dist = np.array([1.0])
for r in sb:
    if r['na'] + r['nb'] == 0:
        continue
    m = r['ka'] + r['kb']; q = r['nb'] / (r['na'] + r['nb'])
    dist = np.convolve(dist, stats.binom.pmf(np.arange(m + 1), m, q))
P('   cap band (own cap - 1 dB): ' + '  '.join('%g: o5c33 %d/%d (F=1/2 %d), ce %d/%d' % (r['p'], r['ka'], r['na'], r['kha'], r['kb'], r['nb']) for r in sb)
  + ' | expected %.1f, conditional Pr[<=k] %.2g' % (sum(r['ka'] * r['nb'] / r['na'] for r in sb if r['na']), dist[:sum(r['kb'] for r in sb) + 1].sum()))
# the failures of o5c33 at u>=2 by score and F
for ps in ('0.0002', '0.0005', '0.001', '0.002'):
    a = R['o5c33_SD6_' + ps]; G = 2 * 10 * math.log10(1 / float(ps))
    P('   o5c33 %s u>=2 failures (g, F): %s' % (ps, ' '.join('(%.1f, %.2f)' % (x[0], x[3]) for x in a['fails'] if x[0] >= G)))
OUTJ['ctest'] = {str(k): v for k, v in ct.items()}
OUTJ['ctest_matched'] = mrows
OUTJ['ctest_85'] = sb


# ================================================================== 5. floor prediction
P('\n' + '=' * 30, 'CHECK 5: floor prediction for o7c33 SD6 at u>=2')
e = F['o7c33_SD6']; c = e['cuts']['2']
A3 = 107.0; Cc = F['o7c33_SD6']['cfit']['C']; Bc = F['o7c33_SD6']['Bcensus']
fl = []
for i, p in enumerate(e['p']):
    if p not in (5e-4, 1e-3, 2e-3, 3e-3):
        continue
    kept = c['n'][i]; Ym = e['Ymax'][i]; N = e['N'][i]
    pred_report = kept * A3 * p ** 3 / Ym
    pred_kept = kept * A3 * p ** 3 * math.exp(-Bc * p) / Ym       # A p^3 e^{-Bp} per attempt, divided by Y per kept
    pred_blind = N * A3 * p ** 3 * math.exp(-Bc * p)             # floor attempts never lose their score
    fl.append(dict(p=p, N=N, kept_u2=kept, Ymax=Ym, pass_frac=kept / (N * Ym), k=c['k'][i], pred_report=pred_report,
                   pred_kept=pred_kept, pred_blind=pred_blind))
    P('   p %g: N %d kept(u>=2) %d Ymax %.4f pass share %.3f k %d | report formula %.3f | A p^3 per kept (e^{-Bp}/Y) %.3f | if the floor always passes the cut %.3f'
      % (p, N, kept, Ym, kept / (N * Ym), c['k'][i], pred_report, pred_kept, pred_blind))
sr = sum(r['pred_report'] for r in fl); sk = sum(r['pred_kept'] for r in fl); sbl = sum(r['pred_blind'] for r in fl)
kobs = sum(r['k'] for r in fl)
P('   totals: observed %d | report %.2f -> Pr[>=%d] %.3g | corrected %.2f -> Pr[>=%d] %.2g | upper variant %.2f -> Pr[>=%d] %.2g'
  % (kobs, sr, kobs, stats.poisson.sf(kobs - 1, sr), sk, kobs, stats.poisson.sf(kobs - 1, sk), sbl, kobs, stats.poisson.sf(kobs - 1, sbl)))
P('   A_3 needed to expect the observed count (corrected): %.0f (90%% interval of the count %s)' % (
  A3 * kobs / sk, [round(A3 * v / sk) for v in (0.5 * stats.chi2.ppf(0.05, 2 * kobs), 0.5 * stats.chi2.ppf(0.95, 2 * kobs + 2))]))
for ps in ('0.0005', '0.001', '0.002', '0.003'):
    a = R.get('o7c33_SD6_' + ps)
    if a:
        G = 2 * 10 * math.log10(1 / float(ps))
        P('   o7c33 %s u>=2 failures (g, gX, gZ, F): %s' % (ps, ' '.join('(%.1f, %.1f, %.1f, %.3f)' % tuple(x) for x in a['fails'] if x[0] >= G)))
OUTJ['floor'] = fl
P('\n--- o7c33 SD6 at cut 0: per-kept failure rate against the exact pair coefficient 236 p^2, with and without 1/Y')
for i, p in enumerate(e['p']):
    if p > 1e-3:
        continue
    a = A['o7c33_SD6_%g' % p]['db'][0]
    k, n = a['k'], a['n']; Ym = e['Ymax'][i]
    lo, hi = 0.5 * stats.chi2.ppf(0.05, 2 * k), 0.5 * stats.chi2.ppf(0.95, 2 * k + 2)
    P('   p %g: k %d n %d rate %.3g [90%%: %.3g, %.3g] | 236 p^2 = %.3g | 236 p^2 / Y = %.3g | Y %.4f' % (
      p, k, n, k / n, lo / n, hi / n, 236 * p * p, 236 * p * p / Ym, Ym))
for key in ('o7c33_SD6_0.0005', 'o7c33_SD6_0.001', 'o7c33_SD6_0.002', 'o7c33_SD6_0.003', 'o9c33_SD6_0.001', 'o5c33_SD6_0.001', 'o5c33_SD6_0.002'):
    P('   max score %s: %.2f, share of kept within 0.5 dB of it %.3f' % (key, R[key]['gmax'],
      sum(R[key]['hist_kept'][int(round((R[key]['gmax'] - 0.5) / 0.01)):]) / R[key]['kept']))


# ================================================================== 6. other statements
P('\n' + '=' * 30, 'CHECK 6: other statements')
def cell(key, p, u):
    a = A['%s_%g' % (key, p)]
    r = a['units'][UC.index(u)]
    return r
for nm in ('o5c33', 'o7c33', 'o9c33', 'o7c35', 'o7c53', 'o7c53_g5', 'o5c33_ce'):
    r = cell(nm + '_SD6', 1e-3, 1)
    P('   %-9s SD6 p=1e-3 u=1: n %d k %d P %.3g  P90 %s  failure rate k/n %.3g' % (nm, r['n'], r['k'], r['P'], r['P90'], r['k'] / r['n']))
for nm in ('o5c33', 'o7c33', 'o9c33', 'o7c35', 'o7c53', 'o7c53_g5', 'o5c33_ce'):
    key = nm + '_SD6'
    a = A['%s_%g' % (key, 2e-4)]
    B = F[key]['Bcensus']
    Y = a['db'][0]['Y']; N = a['N']
    P('   %-9s SD6 p=2e-4: Ymax %.5f e^-Bp %.5f  e^-Bp/Y-1 %+.3f%% +- %.3f%%' % (nm, Y, math.exp(-B * 2e-4), 100 * (math.exp(-B * 2e-4) / Y - 1),
      100 * math.sqrt((1 - Y) / (N * Y))))
for key in ('cult_d3_SD6', 'cult_d5_SD6', 'cult_d3_SI1000', 'cult_d5_SI1000'):
    e = F[key]
    P('   %s -lnY/p: %s' % (key, ' '.join('%g:%.0f' % (p, r) for p, r in zip(e['yield']['p'], e['yield']['ratio']))))
for k in ('o9c33_SD6_0.001', 'o9c33_SD6_0.002', 'o7c33_SD6_0.002', 'o7c33_SD6_0.003', 'o9c33_SD6_0.0005', 'o7c33_SD6_0.001'):
    if k in R:
        P('   gap-0 share of kept attempts %s: %.4f' % (k, R[k]['zero_frac']))
json.dump(OUTJ, open(RES + '/refit.json', 'w'), indent=1, default=float)
P('done')
