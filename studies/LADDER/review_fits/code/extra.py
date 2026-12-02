"""Extra numbers for the review: data hygiene per rebuilt cell, F=1/2-only test at the matched kept share,
Poisson tails for the floor check, two-term deviances for cultivation d1=3."""
import json, math
import numpy as np
from scipy import stats

L = '@QCAT_ROOT@/studies/LADDER'
R = json.load(open(L + '/review_fits/res/rebuild.json'))['cells']
X = json.load(open(L + '/review_fits/res/refit.json'))
print('cell  F>1  F<0  tiny_inf(count,sum)  1e-7<1-F<1e-4  min|g-G| over u in (0.5..5)')
for k, c in R.items():
    md = min(r['mindist'] for r in c['rows'].values() if r['mindist'] is not None and r['G'] > 0)
    nt = sum(r['n'] - r['n_strict'] for r in c['rows'].values() if r['G'] > 0)
    print('%-22s %d %d  %d %.2e  %d  %.2e ties %d' % (k, c['F_gt1'], c['F_lt0'], c['tiny_inf'], c['tiny_inf_sum'], c['near_thr'], md, nt))
# F=1/2 only at matched kept share
m = X['ctest_matched']
tot_exp = 0; logp = 0
for r in m:
    a = R['o5c33_SD6_%s' % ('%g' % r['p'])]
    kha = sum(1 for x in a['fails'] if x[0] >= r['G'] and abs(x[3] - 0.5) < 1e-6)
    tot_exp += kha * r['nb'] / r['na']
    logp += kha * math.log(r['na'] / (r['na'] + r['nb']))
    print('matched p %g: o5c33 F=1/2 %d, ce F=1/2 %d' % (r['p'], kha, r['khb']))
print('F=1/2 at matched share: expected %.1f, observed 0, conditional Pr %.2g' % (tot_exp, math.exp(logp)))
for mu in (2.737, 0.56, 1.41, 1.71):
    print('Pr[K>=6 | %.2f] = %.3g' % (mu, stats.poisson.sf(5, mu)))
d = X['det']['cult_d3_SD6_u1']
print('cult d3 u1: dev pow %.2f, A2+A3 %.2f, A2+A4 %.2f, A3+A4 %.2f' % (d['fit']['dev'], d['two23']['dev'], d['two24']['dev'], d['two34']['dev']))
for key in ('o5c33_SD6_u1', 'o7c33_SD6_u1', 'o9c33_SD6_u1', 'cult_d5_SD6_u1'):
    d = X['det'][key]
    print(key, 'dev pow %.2f A2+A3 %.2f A3+A4 %.2f; A2+A3 coefficients per p^2, p^3: %.3g %.3g; A3+A4 per p^3, p^4: %.3g %.3g' % (
        d['fit']['dev'], d['two23']['dev'], d['two34']['dev'], d['two23']['A1'] / 1e-6, d['two23']['A2'] / 1e-9,
        d['two34']['A1'] / 1e-9, d['two34']['A2'] / 1e-12))
# o5c33 mean infidelity per failure constancy test at u=1 over the window
rows = [r for r in X['infid']['o5c33'] if r[0] == '1' and 2e-4 <= r[1] <= 2e-3 and r[4]]
w = np.array([1 / r[4] ** 2 for r in rows]); y = np.array([r[3] for r in rows])
mbar = (w * y).sum() / w.sum(); chi = (w * (y - mbar) ** 2).sum()
print('o5c33 u=1 mean infidelity per failure: chi2 for a constant %.1f / %d, p = %.2g' % (chi, len(rows) - 1, stats.chi2.sf(chi, len(rows) - 1)))
rows = [r for r in X['infid']['o7c33'] if r[0] == '1' and 2e-4 <= r[1] <= 2e-3 and r[4]]
w = np.array([1 / r[4] ** 2 for r in rows]); y = np.array([r[3] for r in rows])
mbar = (w * y).sum() / w.sum(); chi = (w * (y - mbar) ** 2).sum()
print('o7c33 u=1 mean infidelity per failure: chi2 for a constant %.1f / %d, p = %.2g' % (chi, len(rows) - 1, stats.chi2.sf(chi, len(rows) - 1)))
# deviance tail probabilities from chi2 for the remaining fits
for lab, dv, df in (('o7c35 SD6 u1', 7.73, 2), ('o5c33 SI1000 u1', 4.91, 2), ('o5c33 SI1000 u1.5', 5.77, 2), ('cult_d3 SI1000 u1', 29.96, 3),
                    ('cult_d3 SI1000 u1.5', 17.29, 3), ('o7c53 SI1000 u1', 4.26, 2), ('cult_d3 SD6 u1', 30.06, 3)):
    print('%s: chi2 tail %.2g, interval scale sqrt(dev/dof) %.2f' % (lab, stats.chi2.sf(dv, df), math.sqrt(dv / df)))
