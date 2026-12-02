"""PRELIMINARY figures against the physical error rate p, from the data we have on Oct 21 2026.

    py -3.13 fig_vs_p_prelim.py

Ours: at each (family, p) with a chosen q, the training hist at that q (sweep/hist/train, 1M attempts, not held-out).
Where a held-out pool exists (RC family at 5e-4, no-RC family at 1e-3) the pooled held-out hist replaces it.
Cultivation: the c3 curves of R8C_confirm/data/cult at 5e-4 and 2e-3 (d1 = 3 and 5), and the reported d1 = 3 cuts at
1e-3 (R9V, R10A) for the target view. Cuts, P and P90 as score8c.py.

Figure 1 (no extra cut): infidelity P of every state the protocol keeps, its yield, and qudit-rounds per output.
Figure 2 (fixed targets): yield per attempt at P <= 1e-5 and at P <= 1e-6.
Writes vs_p_prelim_nocut.{png,pdf}, vs_p_prelim_targets.{png,pdf} and vs_p_prelim_numbers.txt next to this file.
"""
import glob, json, os, sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import plot_cc as C  # noqa: E402  (curves, palette, dmc_lib.ul)

D = C.D
SW = D + '/ORCH/cc/sweep'
HELDOUT = {('sd6RA', '0.0005'): [D + '/ORCH/cc/hist_sd6RA5_PIG0_SF0c53.json', D + '/R12R_rtcorr/data/sd6/hist_hoRAc33_PIG0_SF0c53.json'],
           ('siR2', '0.0005'): [D + '/ORCH/cc/histSF0c53_siR25.json', D + '/R12R_rtcorr/data/histSF0c53_R2_5.json'],
           ('sd6P', '0.001'): [D + '/ORCH/cc/hist_sd6I3_PIG0_SF0c53.json', D + '/R12R_rtcorr/data/sd6/hist_ho1e3_PIG0_SF0c53.json'],
           ('siP', '0.001'): [D + '/ORCH/cc/histSF0c53_siP3.json', D + '/R12R_rtcorr/data/histSF0cap53_P_1e3.json']}
FAMS = {'SD6': ('sd6P',), 'SI1000': ('siP',)}   # Oct 22: no-RC only
LABEL = {'sd6RA': 'ours, RC family', 'sd6P': 'ours, no-RC family', 'siR2': 'ours, RC family', 'siP': 'ours, no-RC family'}
COL = {'sd6RA': C.C_OURS, 'siR2': C.C_OURS, 'sd6P': '#eda100', 'siP': '#eda100'}   # slot 1 and slot 4 of the palette
CULT = {'SD6': 'uniform', 'SI1000': 'SI1000'}
CULT_1E3 = {'SD6': (0.395, None, None), 'SI1000': (0.411, 0.292, None)}    # reported d1 = 3 cuts at 1e-3
TG = (1e-5, 1e-6)


def summary(c):
    N, K, P, Ph = C.cum(c)
    if len(N) == 0:   # nothing accepted (cultivation above its threshold): yield 0, no infidelity or volume
        r = dict(P_all=None, P90_all=float('nan'), k_all=0, Y_all=0.0, V_all=None, nt=c['nt'])
        for t in TG:
            r['Y@%g' % t] = r['k@%g' % t] = r['V@%g' % t] = None
        return r
    # with no failure kept at all, P is set by sub-threshold infidelities: below sampling reach, not plotted
    r = dict(P_all=float(P[-1]) if K[-1] > 0 else None, P90_all=float(Ph[-1]), k_all=int(K[-1]), Y_all=float(N[-1] / c['nt']),
             V_all=(c['V'] / N[-1]) if c['V'] else None, nt=c['nt'])
    for t in TG:
        e = C.y_at(c, t)
        if e and e['k'] == 0:   # a cut with no failure is set by sub-threshold infidelities, not counted failures
            e = None
        r['Y@%g' % t] = e['Y'] if e else None
        r['k@%g' % t] = e['k'] if e else None
        r['V@%g' % t] = e['Vout'] if e else None
    return r


def ours():
    out = {}
    for f in sorted(glob.glob(SW + '/qtune/*.json')):
        t = json.load(open(f)); fam, p = t['family'], t['p']
        if fam not in ('sd6P', 'siP'):
            continue
        if (fam, p) in HELDOUT:
            c = C.curve_ours(HELDOUT[(fam, p)]); src = 'held-out'
        else:
            h = '%s/hist/train/%s_%s_q%s_SF0c53.json' % (SW, fam, p, t['pick'])
            if not os.path.exists(h):
                continue
            c = C.curve_ours([h]); src = 'training'
        out[(fam, p)] = dict(summary(c), src=src, q=t['pick'])
    return out


def cult_ev():
    """Expected qudit-rounds per attempt from the volume runs of sweep/cultvol (R7V's sampler, R8C's EV rule)."""
    f = SW + '/cultvol/ev.json'
    return {(r['noise'], r['d1'], float(r['p'])): r['EV'] for r in json.load(open(f))} if os.path.exists(f) else {}


def cult():
    out = {}
    EV = cult_ev()
    for noise, tag in CULT.items():
        for d1 in (3, 5):
            for f in glob.glob('%s/R8C_confirm/data/cult/c3_%s_d%d_p*.json' % (D, tag, d1)) + \
                     glob.glob('%s/cult/c3_%s_d%d_p*.json' % (SW, tag, d1)):
                p = f.rsplit('_p', 1)[1][:-5]
                c = C.curve_cult(f)
                if c['V'] is None and (tag, d1, float(p)) in EV:
                    c['V'] = EV[(tag, d1, float(p))] * c['nt']
                out[(noise, d1, p)] = summary(c)
    return out


P_MIN, P_MAX = 1e-4, 1e-2   # Oct 24: Sohan's range for everything we simulate or compare


def in_range(p):
    return P_MIN * (1 - 1e-9) <= float(p) <= P_MAX * (1 + 1e-9)


def style_p(ax):
    C.style(ax); ax.set_xscale('log'); ax.set_xlim(8e-5, 1.25e-2)
    ax.set_xticks([1e-4, 2e-4, 5e-4, 1e-3, 2e-3, 5e-3, 1e-2])
    ax.set_xticklabels([r'$10^{-4}$', r'$2\times10^{-4}$', r'$5\times10^{-4}$', r'$10^{-3}$', r'$2\times10^{-3}$',
                        r'$5\times10^{-3}$', r'$10^{-2}$'])
    ax.minorticks_off()


def series(O, fam, key):
    pts = sorted((float(p), r[key], r['src']) for (f, p), r in O.items() if f == fam and r.get(key) is not None)
    return pts


def plot_ours(ax, O, fam, key):
    pts = series(O, fam, key)
    if not pts:
        return
    x = [a for a, b, s in pts]; y = [b for a, b, s in pts]
    ax.plot(x, y, color=COL[fam], lw=1.6, zorder=3)
    for a, b, s in pts:
        ax.plot([a], [b], marker='o' if fam in ('sd6RA', 'siR2') else 's', ms=7, color=COL[fam],
                mfc=COL[fam] if s == 'held-out' else C.SURF, mec=COL[fam], mew=1.4, zorder=4)


def plot_cult(ax, K, noise, key):
    for d1, col, mk in ((3, C.C_C3, 'D'), (5, C.C_C5, '^')):
        pts = sorted((float(p), r[key]) for (n, d, p), r in K.items() if n == noise and d == d1 and r[key] is not None)
        if pts:
            ax.plot([a for a, b in pts], [b for a, b in pts], color=col, lw=1.2, ls='--', marker=mk, ms=7, mec=C.SURF, mew=1.0, zorder=3)


def fig_nocut(O, K, out):
    plt.rcParams.update({'font.size': 9, 'mathtext.fontset': 'dejavusans'})
    fig, axs = plt.subplots(2, 3, figsize=(13.5, 7.6), facecolor=C.SURF)
    for i, noise in enumerate(('SD6', 'SI1000')):
        for j, (key, lab, logy) in enumerate((('P_all', 'infidelity $P$ of all kept states', True),
                                              ('Y_all', 'yield per attempt (no extra cut)', False),
                                              ('V_all', 'qudit-rounds per output state', True))):
            ax = axs[i, j]; style_p(ax)
            for fam in FAMS[noise]:
                plot_ours(ax, O, fam, key)
            plot_cult(ax, K, noise, key)
            if logy:
                ax.set_yscale('log')
            else:
                ax.set_ylim(0, 1)
            ax.set_ylabel(lab, color=C.INK)
            ax.set_title('%s: %s' % (noise, ('output infidelity', 'yield', 'volume')[j]), color=C.INK, fontsize=10, loc='left')
            if i == 1:
                ax.set_xlabel('physical error rate $p$', color=C.INK)
    fig.legend(handles=legend(), loc='lower center', ncol=5, frameon=False, fontsize=8, labelcolor=C.INK, bbox_to_anchor=(0.5, -0.005))
    fig.suptitle('PRELIMINARY. No extra cut: everything the protocol keeps, against $p$ (circuit-level SD6 and SI1000)\n'
                 'Ours (no-RC design, $q_0$): 1M attempts per point (open) or the held-out pools (filled). Infidelity points with no failure in the sample (below sampling reach) are left out.',
                 color=C.INK, fontsize=10, x=0.04, ha='left', y=0.995)
    fig.tight_layout(rect=(0, 0.05, 1, 0.95))
    for ext in ('png', 'pdf'):
        fig.savefig(out + '.' + ext, dpi=200, facecolor=C.SURF)
    plt.close(fig)


def fig_targets(O, K, out):
    fig, axs = plt.subplots(2, 2, figsize=(10.5, 7.4), facecolor=C.SURF)
    for i, noise in enumerate(('SD6', 'SI1000')):
        for j, t in enumerate(TG):
            ax = axs[i, j]; style_p(ax); key = 'Y@%g' % t
            for fam in FAMS[noise]:
                plot_ours(ax, O, fam, key)
            plot_cult(ax, K, noise, key)
            y3 = CULT_1E3[noise][(0, 2)[j]]   # reported cuts are at 1e-5, 3e-6, 1e-6
            if y3 is not None:
                ax.plot([1e-3], [y3], marker='D', ms=7, color=C.C_C3, mec=C.SURF, mew=1.0, zorder=4)
            ax.set_ylim(0, 1)
            ax.set_ylabel('yield per attempt at $P\\leq%s$' % C.TG_TEX[t].strip('$'), color=C.INK)
            ax.set_title('%s: yield at %s' % (noise, C.TG_TEX[t]), color=C.INK, fontsize=10, loc='left')
            if i == 1:
                ax.set_xlabel('physical error rate $p$', color=C.INK)
    fig.legend(handles=legend(), loc='lower center', ncol=5, frameon=False, fontsize=8, labelcolor=C.INK, bbox_to_anchor=(0.5, -0.005))
    fig.suptitle('PRELIMINARY. Yield at fixed targets against $p$. A point is drawn only where the cut keeps at least one\n'
                 'failure. Our training points have 1M attempts, too few for most $10^{-6}$ cuts.',
                 color=C.INK, fontsize=10, x=0.04, ha='left', y=0.995)
    fig.tight_layout(rect=(0, 0.06, 1, 0.94))
    for ext in ('png', 'pdf'):
        fig.savefig(out + '.' + ext, dpi=200, facecolor=C.SURF)
    plt.close(fig)


def legend():
    return [Line2D([], [], color='#eda100', marker='s', lw=1.6, ms=6, mfc=C.SURF, label='ours (no-RC design)'),
            Line2D([], [], color=C.C_C3, marker='D', lw=1.2, ls='--', ms=6, label='cultivation $d_1=3$'),
            Line2D([], [], color=C.C_C5, marker='^', lw=1.2, ls='--', ms=6, label='cultivation $d_1=5$'),
            Line2D([], [], color=C.INK2, marker='o', lw=0, ms=6, label='filled: held-out pool')]


def main():
    O, K = ours(), cult()
    O = {k: v for k, v in O.items() if in_range(k[1])}
    K = {k: v for k, v in K.items() if in_range(k[2])}
    lines = ['ours (family p source q): P_all P90_all k_all Y_all V_all | Y@1e-5 (k) | Y@1e-6 (k)']
    for (fam, p), r in sorted(O.items(), key=lambda x: (x[0][0], float(x[0][1]))):
        lines.append('%-6s %-7s %-8s q %-9s P %.2e (P90 %.1e, k%d) Y %.4f V/out %.0f | %s | %s' % (
            fam, p, r['src'], r['q'], r['P_all'] or 0, r['P90_all'], r['k_all'], r['Y_all'], r['V_all'] or 0,
            ('%.4f (k%d)' % (r['Y@1e-05'], r['k@1e-05'])) if r['Y@1e-05'] is not None else 'none',
            ('%.4f (k%d)' % (r['Y@1e-06'], r['k@1e-06'])) if r['Y@1e-06'] is not None else 'none'))
    lines.append('cultivation (noise d1 p): P_all Y_all V_all | Y@1e-5 | Y@1e-6')
    for (noise, d1, p), r in sorted(K.items()):
        lines.append('%-6s d%d %-6s P %.2e Y %.4f V/out %.0f | %s | %s' % (
            noise, d1, p, r['P_all'] or 0, r['Y_all'], r['V_all'] or 0, r['Y@1e-05'], r['Y@1e-06']))
    open(HERE + '/vs_p_prelim_numbers.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    fig_nocut(O, K, HERE + '/vs_p_prelim_nocut')
    fig_targets(O, K, HERE + '/vs_p_prelim_targets')


if __name__ == '__main__':
    main()
