"""Figures of the ladder (matplotlib, run on a node with the venv).

    python3 fig.py <fits.json> <outdir>

fig_yield      B per design point: the exact census value (open diamond) and the value fitted to the simulated
               Y_max(p) = exp(-B p) (dot), with cultivation d1 = 3 and 5 (fit only). One panel per noise model.
fig_P_u1, fig_P_u2
               P at a cut of u fault units against p. Four small multiples per noise model: the outer ladder, the
               catalyst ladder, the catalyst-readout test (o5c33 against o5c33_ce) and cultivation. Each series shows
               the Poisson fit of the exponent over its window as a dashed line and the fitted t in its label.
fig_tradeoff   P against Y at p = 1e-3, cuts u = 0.5 to 3, the same small multiples.
Palette: the project's reference palette (studies/ORCH/cc/figs/plot_cc.py). Ordered ladders use one hue in three
lightness steps plus a marker shape each, so no series relies on colour alone. A failure is 1 - F > 1e-6. Open
markers with a downward arrow are 90% upper limits where a cut keeps no failure.
"""
import json, math, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from scipy.stats import chi2

SURF, INK, INK2, GRID = '#fcfcfb', '#0b0b0b', '#52514e', '#e4e3df'
BLUE = ('#9cc3ef', '#2a78d6', '#164a8c')
ORANGE = ('#eb6834', '#9a3a12')
PINK, GREEN, YELLOW = '#e87ba4', '#008300', '#eda100'
PANELS = [
    ('outer ladder, $3\\times3$ catalyst', [('o5c33', 'outer $5\\times5$', BLUE[0], 'o'), ('o7c33', 'outer $7\\times7$', BLUE[1], 's'),
                                           ('o9c33', 'outer $9\\times9$', BLUE[2], 'D')]),
    ('catalyst ladder, $7\\times7$ outer', [('o7c33', 'cat $3\\times3$', BLUE[1], 's'), ('o7c53', 'cat $5\\times3$, 3 groups', PINK, '^'),
                                            ('o7c53_g5', 'cat $5\\times3$, 5 groups', GREEN, 'v')]),
    ('catalyst readouts in gate 2, $5\\times5$ outer', [('o5c33', '$c=2$', BLUE[0], 'o'), ('o5c33_ce', '$c=3$ (cat_end)', YELLOW, 'P')]),
    ('cultivation', [('cult_d3', '$d_1=3$', ORANGE[0], 'o'), ('cult_d5', '$d_1=5$', ORANGE[1], 's')]),
]
NAMES = {'o5c33': 'outer $5\\times5$, cat $3\\times3$', 'o5c33_ce': 'outer $5\\times5$, cat $3\\times3$, end cycle',
         'o7c33': 'outer $7\\times7$, cat $3\\times3$', 'o9c33': 'outer $9\\times9$, cat $3\\times3$',
         'o7c35': 'outer $7\\times7$, cat $3\\times5$', 'o7c53': 'outer $7\\times7$, cat $5\\times3$, 3 groups',
         'o7c53_g5': 'outer $7\\times7$, cat $5\\times3$, 5 groups',
         'cult_d3': 'cultivation $d_1=3$', 'cult_d5': 'cultivation $d_1=5$'}
ORDER = ['o5c33', 'o5c33_ce', 'o7c33', 'o9c33', 'o7c35', 'o7c53', 'o7c53_g5', 'cult_d3', 'cult_d5']


def style(ax):
    ax.set_facecolor(SURF)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color(INK2); ax.spines[s].set_linewidth(0.8)
    ax.tick_params(colors=INK2, labelcolor=INK2, labelsize=8.5, width=0.8)
    ax.grid(True, which='major', color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def ul90(k):
    return 0.5 * chi2.ppf(0.90, 2 * (k + 1))


def ll90(k):
    return 0.5 * chi2.ppf(0.10, 2 * k) if k > 0 else 0.0


def fig_yield(F, out):
    fig, axs = plt.subplots(1, 2, figsize=(11.5, 4.6), facecolor=SURF, sharey=True)
    for ax, noise in zip(axs, ('SD6', 'SI1000')):
        style(ax)
        ys = list(range(len(ORDER)))[::-1]
        for y, name in zip(ys, ORDER):
            e = F.get('%s_%s' % (name, noise))
            if not e:
                continue
            col = ORANGE[0] if name.startswith('cult') else BLUE[1]
            Bf = e['yield']['B']
            has_fit = Bf == Bf
            if has_fit:
                ax.plot([Bf], [y], 'o', ms=8, color=col, mec=SURF, mew=1.2, zorder=3)
            lab = '%.0f' % Bf if has_fit else ''
            if e.get('Bcensus'):
                ax.plot([e['Bcensus']], [y], 'D', ms=9, mfc='none', mec=INK, mew=1.1, zorder=4)
                lab = 'census %.0f, fit %.0f' % (e['Bcensus'], Bf) if has_fit else 'census %.0f' % e['Bcensus']
            ax.text(max(Bf if has_fit else 0, e.get('Bcensus') or 0) + 70, y, lab, color=INK2, fontsize=7.5, va='center')
        ax.set_yticks(ys)
        ax.set_yticklabels([NAMES[n] for n in ORDER], color=INK, fontsize=8.5)
        ax.set_xlim(0, 4300)
        ax.set_xlabel('yield coefficient $B$, with $Y_{\\max}\\approx e^{-Bp}$', color=INK)
        ax.set_title(noise, color=INK, fontsize=10, loc='left')
    axs[0].plot([], [], 'o', color=BLUE[1], label='fit to simulated $Y_{\\max}$, $p\\leq5\\times10^{-4}$, our points')
    axs[0].plot([], [], 'o', color=ORANGE[0], label='the same fit, cultivation')
    axs[0].plot([], [], 'D', mfc='none', mec=INK, label='exact single-fault census')
    axs[0].legend(loc='upper right', fontsize=7.5, frameon=False)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig('%s/fig_yield.%s' % (out, ext), dpi=200, facecolor=SURF)
    plt.close(fig)


def series(ax, e, cut, col, mk, lab):
    c = e['cuts'].get(cut)
    if not c:
        return
    p = np.array(e['p']); n = np.array(c['n'], float); k = np.array(c['k'], float); P = np.array(c['P'], float)
    has = (k > 0) & (n > 0)
    eps = np.where(has, P * n / np.maximum(k, 1), 0)          # mean infidelity per failure
    if has.any():
        lo = np.array([ll90(k[i]) * eps[i] / n[i] if has[i] else 0 for i in range(len(k))])
        hi = np.array([ul90(k[i]) * eps[i] / n[i] if has[i] else 0 for i in range(len(k))])
        ax.errorbar(p[has], P[has], yerr=[P[has] - lo[has], hi[has] - P[has]], fmt=mk, ms=6, color=col, mec=SURF,
                    mew=0.9, elinewidth=0.9, capsize=0, zorder=3, label=lab)
    zero = (k == 0) & (n > 5e5)          # limits from smaller samples sit far above the data and only add clutter
    for x, y in zip(p[zero], 2.303 / n[zero]):
        ax.plot([x], [y], mk, ms=6, mfc='none', mec=col, mew=1.0, zorder=3)
        ax.annotate('', xy=(x, y / 2.5), xytext=(x, y), arrowprops=dict(arrowstyle='->', color=col, lw=0.8))
    f = c.get('fit')
    if f and has.any():
        pw = e.get('pwin', [1e-4, 2e-3])
        lo_, hi_ = max(pw[0], p[has].min()), min(pw[1], p[has].max())
        if hi_ > lo_:
            xs = np.geomspace(lo_, hi_, 20)
            epsm = float(np.sum(P[has] * n[has]) / np.sum(k[has]))
            ax.plot(xs, f['a'] * (xs / 1e-3) ** f['t'] * epsm, color=col, lw=1.0, ls='--', zorder=2)


def fig_P(F, cut, out):
    fig, axs = plt.subplots(2, 4, figsize=(16, 7.6), facecolor=SURF, sharex=True, sharey=True)
    for i, noise in enumerate(('SD6', 'SI1000')):
        for j, (title, members) in enumerate(PANELS):
            ax = axs[i, j]; style(ax)
            ax.set_xscale('log'); ax.set_yscale('log')
            for name, lab, col, mk in members:
                e = F.get('%s_%s' % (name, noise))
                if not e:
                    continue
                f = e['cuts'].get(cut, {}).get('fit')
                series(ax, e, cut, col, mk, lab + (', $t=%.1f^{+%.1f}_{-%.1f}$' % (f['t'], f['hi'] - f['t'], f['t'] - f['lo'])
                                                    if f else ''))
            ax.set_title('%s\n%s' % (noise, title), color=INK, fontsize=9, loc='left')
            ax.legend(loc='upper left', fontsize=7, frameon=False)
            ax.set_xlim(8e-5, 4e-3); ax.set_ylim(3e-9, 3e-2)
            if i == 1:
                ax.set_xlabel('physical error rate $p$', color=INK)
            if j == 0:
                ax.set_ylabel('$P$ of kept states, cut $u=%s$ fault units' % cut, color=INK)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig('%s/fig_P_u%s.%s' % (out, cut.replace('.', 'p'), ext), dpi=200, facecolor=SURF)
    plt.close(fig)


def fig_tradeoff(F, out, p0=1e-3):
    fig, axs = plt.subplots(2, 4, figsize=(16, 7.6), facecolor=SURF, sharey=True)
    for i, noise in enumerate(('SD6', 'SI1000')):
        for j, (title, members) in enumerate(PANELS):
            ax = axs[i, j]; style(ax); ax.set_yscale('log')
            for name, lab, col, mk in members:
                e = F.get('%s_%s' % (name, noise))
                if not e or p0 not in e['p']:
                    continue
                ip = e['p'].index(p0)
                cuts = [c for c in ('0.5', '1', '1.5', '2', '2.5', '3') if c in e['cuts']]
                Y = [e['cuts'][c]['Y'][ip] for c in cuts]
                P = [e['cuts'][c]['P'][ip] if e['cuts'][c]['k'][ip] else float('nan') for c in cuts]
                ax.plot(Y, P, '-' + mk, color=col, ms=5, lw=1.4, mec=SURF, mew=0.8, label=lab)
            ax.set_title('%s, $p=10^{-3}$\n%s' % (noise, title), color=INK, fontsize=9, loc='left')
            ax.legend(loc='lower right', fontsize=7, frameon=False)
            if i == 1:
                ax.set_xlabel('yield per attempt $Y$', color=INK)
            if j == 0:
                ax.set_ylabel('$P$ of kept states', color=INK)
    fig.tight_layout()
    for ext in ('png', 'pdf'):
        fig.savefig('%s/fig_tradeoff.%s' % (out, ext), dpi=200, facecolor=SURF)
    plt.close(fig)


def main():
    F = json.load(open(sys.argv[1])); out = sys.argv[2]
    os.makedirs(out, exist_ok=True)
    plt.rcParams.update({'font.size': 9, 'mathtext.fontset': 'dejavusans'})
    fig_yield(F, out)
    for cut in ('1', '2'):
        fig_P(F, cut, out)
    fig_tradeoff(F, out)
    print('figures in', out)


if __name__ == '__main__':
    main()
