"""Figures against p from the finished sweep of Oct 22 2026 (all 34 points of ours, cultivation at every grid p).

    py -3.13 fig_vs_p_oct22.py

Same data rules and panels as fig_vs_p_prelim.py, with two changes:
1. A point with no failure in its sample (k = 0) is drawn as its 90% upper limit (open down-triangle) on the
   infidelity panels instead of being left out. Below about 1e-4 that limit is set by the sample size, not by the
   protocol, so these triangles say only that P is below them.
2. Cultivation points whose sample kept no attempt at all (above its threshold) are skipped instead of crashing.
Cultivation curves at the new grid points come from sweep/cult/c3_*.json, built on Oct 22 with
R8C_confirm/code/c3_hist_files.py from the cultrun.py chunks. They carry no EV, so cultivation volume is drawn only
where R8C or batch 1 supplied one.
Writes vs_p_oct22_nocut.{png,pdf}, vs_p_oct22_targets.{png,pdf} and vs_p_oct22_numbers.txt next to this file.
"""
import glob, os, sys
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import fig_vs_p_prelim as F  # noqa: E402
C = F.C
STEM = HERE + '/vs_p_oct22'


def cult():
    out = {}
    for noise, tag in F.CULT.items():
        for d1 in (3, 5):
            for f in glob.glob('%s/R8C_confirm/data/cult/c3_%s_d%d_p*.json' % (F.D, tag, d1)) + \
                     glob.glob('%s/cult/c3_%s_d%d_p*.json' % (F.SW, tag, d1)):
                c = C.curve_cult(f)
                if len(c['n']) == 0:   # no attempt kept: cultivation above its threshold at this p
                    continue
                out[(noise, d1, f.rsplit('_p', 1)[1][:-5])] = F.summary(c)
    return out


def limits_ours(ax, O, fam):
    pts = sorted((float(p), r['P90_all']) for (f, p), r in O.items() if f == fam and r['P_all'] is None)
    if pts:
        ax.plot([a for a, b in pts], [b for a, b in pts], ls='none', marker='v', ms=7, mfc=C.SURF, mec=F.COL[fam],
                mew=1.4, zorder=4)


def limits_cult(ax, K, noise):
    for d1, col in ((3, C.C_C3), (5, C.C_C5)):
        pts = sorted((float(p), r['P90_all']) for (n, d, p), r in K.items() if n == noise and d == d1 and r['P_all'] is None)
        if pts:
            ax.plot([a for a, b in pts], [b for a, b in pts], ls='none', marker='v', ms=6, mfc=C.SURF, mec=col, mew=1.2,
                    zorder=3)


def legend():
    return F.legend() + [Line2D([], [], color=C.INK2, marker='v', lw=0, ms=6, mfc=C.SURF,
                                label='no failure seen: 90% upper limit')]


def fig_nocut(O, K, out):
    plt.rcParams.update({'font.size': 9, 'mathtext.fontset': 'dejavusans'})
    fig, axs = plt.subplots(2, 3, figsize=(13.5, 7.6), facecolor=C.SURF)
    for i, noise in enumerate(('SD6', 'SI1000')):
        for j, (key, lab, logy) in enumerate((('P_all', 'infidelity $P$ of all kept states', True),
                                              ('Y_all', 'yield per attempt (no extra cut)', False),
                                              ('V_all', 'qudit-rounds per output state', True))):
            ax = axs[i, j]; F.style_p(ax)
            for fam in F.FAMS[noise]:
                F.plot_ours(ax, O, fam, key)
                if key == 'P_all':
                    limits_ours(ax, O, fam)
            F.plot_cult(ax, K, noise, key)
            if key == 'P_all':
                limits_cult(ax, K, noise)
            if logy:
                ax.set_yscale('log')
            else:
                ax.set_ylim(0, 1.02)
            ax.set_ylabel(lab, color=C.INK)
            ax.set_title('%s: %s' % (noise, ('output infidelity', 'yield', 'volume')[j]), color=C.INK, fontsize=10, loc='left')
            if i == 1:
                ax.set_xlabel('physical error rate $p$', color=C.INK)
    fig.legend(handles=legend(), loc='lower center', ncol=5, frameon=False, fontsize=8, labelcolor=C.INK, bbox_to_anchor=(0.5, -0.005))
    fig.suptitle('PRELIMINARY (sweep data of Oct 22). No extra cut: everything the protocol keeps, against $p$\n'
                 'Ours (no-RC design, $q_0$): 1M attempts per point (open) or the held-out pools at $10^{-3}$ (filled). '
                 'Triangles: no failure in the sample, drawn at $2.303/N_{\\rm kept}$.',
                 color=C.INK, fontsize=10, x=0.04, ha='left', y=0.995)
    fig.tight_layout(rect=(0, 0.05, 1, 0.95))
    for ext in ('png', 'pdf'):
        fig.savefig(out + '.' + ext, dpi=200, facecolor=C.SURF)
    plt.close(fig)


def main():
    O, K = F.ours(), cult()
    lines = ['ours (family p source q): P_all P90_all k_all Y_all V_all | Y@1e-5 (k) | Y@1e-6 (k)']
    for (fam, p), r in sorted(O.items(), key=lambda x: (x[0][0], float(x[0][1]))):
        lines.append('%-6s %-9s %-8s q %-9s P %.2e (P90 %.1e, k%d) Y %.4f V/out %.0f | %s | %s' % (
            fam, p, r['src'], r['q'], r['P_all'] or 0, r['P90_all'], r['k_all'], r['Y_all'], r['V_all'] or 0,
            ('%.4f (k%d)' % (r['Y@1e-05'], r['k@1e-05'])) if r['Y@1e-05'] is not None else 'none',
            ('%.4f (k%d)' % (r['Y@1e-06'], r['k@1e-06'])) if r['Y@1e-06'] is not None else 'none'))
    lines.append('cultivation (noise d1 p): P_all (P90_all, k_all) Y_all V_all | Y@1e-5 | Y@1e-6')
    for (noise, d1, p), r in sorted(K.items(), key=lambda x: (x[0][0], x[0][1], float(x[0][2]))):
        lines.append('%-6s d%d %-9s P %.2e (P90 %.1e, k%d) Y %.4f V/out %.0f | %s | %s' % (
            noise, d1, p, r['P_all'] or 0, r['P90_all'], r['k_all'], r['Y_all'], r['V_all'] or 0, r['Y@1e-05'], r['Y@1e-06']))
    open(STEM + '_numbers.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    fig_nocut(O, K, STEM + '_nocut')
    F.fig_targets(O, K, STEM + '_targets')


if __name__ == '__main__':
    main()
