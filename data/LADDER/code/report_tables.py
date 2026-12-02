"""Markdown tables for REPORT.md from fits.json (fit.py) and ana.json (ana.py).

    python3 report_tables.py <fits.json> <ana.json> > tables.md
"""
import json, math, sys
from scipy.stats import chi2, poisson

F = json.load(open(sys.argv[1]))
A = json.load(open(sys.argv[2]))
ORDER = ['o5c33', 'o5c33_ce', 'o7c33', 'o9c33', 'o7c35', 'o7c53', 'o7c53_g5']
KNOBS = {  # w, n2, dX, dZ, g_X, c (catalyst readouts in gate 2), d_out
    'o5c33': (5, 9, 3, 3, 2, 2, 5), 'o5c33_ce': (5, 9, 3, 3, 2, 3, 5), 'o7c33': (7, 9, 3, 3, 2, 3, 7),
    'o9c33': (9, 9, 3, 3, 2, 3, 9), 'o7c35': (7, 15, 3, 5, 2, 3, 7), 'o7c53': (7, 15, 5, 3, 3, 3, 7),
    'o7c53_g5': (7, 15, 5, 3, 2, 3, 7)}


def tfloor(k):
    w, n2, dX, dZ, gX, c, d = k
    return min(dX, 2 + dX - gX, c, 2 * dZ, d)


def fmt_t(f):
    if not f:
        return 'no fit'
    return '%.2f [%.2f, %.2f]%s' % (f['t'], f['lo'], f['hi'], ' scaled' if f.get('scaled') else '')


def kwin(e, c):
    lo, hi = e.get('pwin') or (2e-4, 2e-3)
    return sum(k for p, k in zip(e['p'], c['k']) if lo * 0.999 <= p <= hi * 1.001)


print('### Knobs and predictions\n')
print('| point | $w$ | $n_2$ | $d_X^{\\rm cat}$ | $d_Z^{\\rm cat}$ | $g_X$ | $c$ | $d_{\\rm out}$ | $t_{\\rm floor}$ | outer term at $u=1$ |')
print('|---|---|---|---|---|---|---|---|---|---|')
for n in ORDER:
    k = KNOBS[n]
    print('| %s | %d | %d | %d | %d | %d | %d | %d | %d | %d |' % ((n,) + k + (tfloor(k), math.ceil((k[6] + 1) / 2))))

for noise in ('SD6', 'SI1000'):
    print('\n### Yield, %s\n' % noise)
    print('| point | census $B$ | $C$, constant | $\\chi^2$/ndf | $C$ with a cubic term | $Y_{\\max}$ at $10^{-3}$ measured | $e^{-Bp-Cp^2}$ | $e^{-Bp}$ |')
    print('|---|---|---|---|---|---|---|---|')
    for n in ORDER + ['cult_d3', 'cult_d5']:
        e = F.get('%s_%s' % (n, noise))
        if not e:
            continue
        if 1e-3 in e['p']:
            i = e['p'].index(1e-3); Ym = e['Ymax'][i]
        else:
            Ym = float('nan')
        cf = e.get('cfit')
        if cf:
            c3 = ('%.0f $\\pm$ %.0f' % (cf['C3'], cf['C3err'])) if 'C3' in cf else ''
            print('| %s | %.1f | %.0f $\\pm$ %.0f | %.1f/%d | %s | %.4f | %.4f | %.4f |' % (
                n, cf['B'], cf['C'], cf['Cerr'], cf['chi2'], cf['ndf'], c3, Ym, math.exp(-cf['B'] * 1e-3 - cf['C'] * 1e-6),
                math.exp(-cf['B'] * 1e-3)))
        else:
            r = [v for p, v in zip(e['p'], e['yield']['ratio']) if 1e-4 <= p <= 3.001e-3]
            print('| %s | $-\\ln Y_{\\max}/p$ %.0f to %.0f | | | | %.4f | | |' % (n, max(r), min(r), Ym))

for noise in ('SD6', 'SI1000'):
    print('\n### Fitted exponents, %s\n' % noise)
    print('| point | window | $t$ at $u=1$ | failures | $t$ at $u=1.5$ | failures | $t$ at $u=2$ | failures |')
    print('|---|---|---|---|---|---|---|---|')
    for n in ORDER + ['cult_d3', 'cult_d5']:
        e = F.get('%s_%s' % (n, noise))
        if not e:
            continue
        pw = e.get('pwin') or ['', '']
        row = '| %s | %s | ' % (n, ('%g to %g' % tuple(pw)) if pw[0] else '')
        for u in ('1', '1.5', '2'):
            c = e['cuts'].get(u)
            row += '%s | %d | ' % (fmt_t(c.get('fit')), kwin(e, c)) if c else ' | | '
        print(row)

# The catalyst readout test is in code/ctest.py (matched kept share, conditional binomial per p).
