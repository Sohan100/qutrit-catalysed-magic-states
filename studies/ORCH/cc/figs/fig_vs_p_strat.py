"""Infidelity and yield against p down to 1e-7, with the fault-order (strat) estimates of the Dec 2 2026 campaign.

    python fig_vs_p_strat.py          (venv active; reads sweep/hist/strat/score_*.json from strat/stratscore.py)

Direct sweep points and cultivation are drawn as in fig_vs_p_oct22.py, over the whole simulated range instead of the
Oct 24 comparison range (1e-4 to 1e-2, left unshaded). Strat points (diamonds) are P = sum_k P(k;p) s_k / A with the
bar up to P_hi(k>=2), the sum of per-stratum 90% limits over k >= 2. That bar treats k <= 1 as failure-free: the pass
is exact there (zero mode and census), but growth faults in those strata are not bounded. With every stratum counted,
the limit sits near 1e-4 at every p, set by the 20000-attempt k = 0 stratum, so it is not drawn.
The dotted line is P proportional to p^2 through the strat point at 1e-4.
Writes vs_p_strat.{png,pdf} and vs_p_strat_numbers.txt next to this file.
"""
import glob, json, os, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fig_vs_p_prelim as F  # noqa: E402
import fig_vs_p_oct22 as G  # noqa: E402
C = F.C
STEM = HERE + '/vs_p_strat'
C_ST = '#6b3fa0'
FAM = {'SD6': 'sd6P', 'SI1000': 'siP'}


def strat():
    out = {}
    for f in glob.glob(F.SW + '/hist/strat/score_*.json'):
        r = json.load(open(f))
        out[(r['family'], r['p'])] = r
    return out


def style(ax):
    C.style(ax); ax.set_xscale('log'); ax.set_xlim(5e-8, 1.4e-2)
    ax.set_xticks([1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2])
    ax.set_xticklabels([r'$10^{-%d}$' % e for e in (7, 6, 5, 4, 3, 2)])
    ax.minorticks_off()
    ax.axvspan(5e-8, 1e-4, color=C.GRID, alpha=0.35, lw=0, zorder=0)


def plot_strat(ax, S, fam, key):
    pts = sorted((float(p), r) for (f, p), r in S.items() if f == fam)
    if not pts:
        return
    x = [a for a, r in pts]
    if key == 'P':
        y = [r['P'] for a, r in pts]
        for a, r in pts:
            ax.plot([a, a], [r['P'], r['P_hi_k2']], color=C_ST, lw=1.2, zorder=4)
            ax.plot([a], [r['P_hi_k2']], marker='_', ms=9, mew=1.4, color=C_ST, zorder=4)
        ref = dict(pts).get(1e-4)
        if ref:
            xs = [5e-8, 1.4e-2]
            ax.plot(xs, [ref['P'] * (v / 1e-4) ** 2 for v in xs], color=C.INK2, lw=0.8, ls=':', zorder=2)
    else:
        y = [r['A'] for a, r in pts]
    ax.plot(x, y, color=C_ST, lw=1.2, marker='D', ms=6.5, mfc=C_ST, mec=C.SURF, mew=0.8, zorder=5)


def legend():
    return [Line2D([], [], color='#eda100', marker='s', lw=1.6, ms=6, mfc=C.SURF, label='ours, direct sweep'),
            Line2D([], [], color=C_ST, marker='D', lw=1.2, ms=6, mec=C.SURF,
                   label='ours, fault-order strata (bar: 90% limit over $k\\geq2$)'),
            Line2D([], [], color=C.C_C3, marker='D', lw=1.2, ls='--', ms=6, label='cultivation $d_1=3$'),
            Line2D([], [], color=C.C_C5, marker='^', lw=1.2, ls='--', ms=6, label='cultivation $d_1=5$'),
            Line2D([], [], color=C.INK2, marker='v', lw=0, ms=6, mfc=C.SURF, label='no failure seen: 90% upper limit'),
            Line2D([], [], color=C.INK2, lw=0.8, ls=':', label='$\\propto p^2$ through the strat point at $10^{-4}$')]


def main():
    O, K, S = F.ours(), G.cult(), strat()
    plt.rcParams.update({'font.size': 9, 'mathtext.fontset': 'dejavusans'})
    fig, axs = plt.subplots(2, 2, figsize=(12, 8), facecolor=C.SURF)
    for i, noise in enumerate(('SD6', 'SI1000')):
        fam = FAM[noise]
        for j, (key, skey, lab) in enumerate((('P_all', 'P', 'infidelity $P$ of all kept states'),
                                              ('Y_all', 'A', 'yield per attempt (no extra cut)'))):
            ax = axs[i, j]; style(ax)
            F.plot_ours(ax, O, fam, key)
            F.plot_cult(ax, K, noise, key)
            if key == 'P_all':
                G.limits_ours(ax, O, fam); G.limits_cult(ax, K, noise)
                ax.set_yscale('log'); ax.set_ylim(1e-13, 1)
            else:
                ax.set_ylim(0, 1.02)
            plot_strat(ax, S, fam, skey)
            ax.set_ylabel(lab, color=C.INK)
            ax.set_title('%s: %s' % (noise, ('output infidelity', 'yield')[j]), color=C.INK, fontsize=10, loc='left')
            if i == 1:
                ax.set_xlabel('physical error rate $p$', color=C.INK)
    fig.legend(handles=legend(), loc='lower center', ncol=3, frameon=False, fontsize=8, labelcolor=C.INK,
               bbox_to_anchor=(0.5, -0.005))
    fig.suptitle('Fault-order estimates down to $p=10^{-7}$ (Dec 2 campaign, 268 chunks). No extra cut.\n'
                 'Shaded: below the Oct 24 comparison range. Strat bars treat $k\\leq1$ pass faults as failure-free; '
                 'growth faults in those strata are not yet bounded.', color=C.INK, fontsize=10, x=0.04, ha='left',
                 y=0.995)
    fig.subplots_adjust(left=0.07, right=0.985, top=0.885, bottom=0.14, hspace=0.3, wspace=0.17)
    for ext in ('png', 'pdf'):
        fig.savefig(STEM + '.' + ext, dpi=200, facecolor=C.SURF)
    plt.close(fig)
    lines = ['strat (family p): A P P_hi(k>=2) P_hi(all) | direct: yield failures P (P90)']
    for (fam, p), r in sorted(S.items(), key=lambda x: (x[0][0], float(x[0][1]))):
        d = r.get('direct') or {}
        lines.append('%-5s %-9s A %.5f P %.3e P_hi(k>=2) %.3e P_hi(all) %.3e | %s' % (
            fam, p, r['A'], r['P'], r['P_hi_k2'], r['P_hi'],
            ('yield %.5f k%d P %s (P90 %.2e)' % (d['kept'] / d['n'], d['failures'],
                                                ('%.3e' % d['P']) if d['P'] else '-', d['P90'])) if d else 'none'))
    open(STEM + '_numbers.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))


if __name__ == '__main__':
    main()
