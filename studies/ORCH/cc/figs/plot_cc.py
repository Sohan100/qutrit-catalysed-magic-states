"""Graphs of the CC held-out pools against cultivation, from the hist summaries the boards use.

    py -3.13 plot_cc.py            (from anywhere, paths are relative to this file)

Curves follow R8C_confirm/code/score8c.py: per attempt (every abort counted), cuts at bin edges, P = mean infidelity
of the kept states, failures 1 - F > 1e-6, 90% Poisson upper limits from dmc_lib.ul (the band runs from P up to it).
Restart-folded view: ours n_kept / (n_total - n_cprep), cultivation Y / (1 - f_inj).

Ours: the CC pools pooled with the earlier held-out (R12R's at 5e-4, the final hists of HANDOFF.md at 1e-3).
Cultivation: the c3 files of R8C_confirm/data/cult at 5e-4. No cultivation curve file at 1e-3 came with the handoff,
so at 1e-3 cultivation is drawn as its reported cut points (R9V_verify, R10A_si1000g), with P at most the target.

Writes yield_vs_infidelity{,_folded}.{png,pdf}, vs_p_sketch.{png,pdf} and numbers.txt next to this file.
"""
import json, os, sys
import numpy as np
from scipy.stats import binom
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..'))
D = BASE + '/studies'
sys.path.insert(0, BASE + '/src/shared/c25/dmc')
from dmc_lib import ul

TG = (1e-5, 3e-6, 1e-6)
TG_TEX = {1e-5: r'$10^{-5}$', 3e-6: r'$3\times10^{-6}$', 1e-6: r'$10^{-6}$'}
ARM = 'grow:ZM+C'
MIN_KEPT = 2000          # curves stop where fewer states are kept

# reference palette, first three categorical slots (validated all-pairs, light mode)
SURF, INK, INK2, GRID = '#fcfcfb', '#0b0b0b', '#52514e', '#e4e3df'
C_OURS, C_C3, C_C5 = '#2a78d6', '#eb6834', '#1baf7a'

SET = {
    ('SD6', 5e-4): dict(ours=[D + '/ORCH/cc/hist_sd6RA5_PIG0_SF0c53.json', D + '/R12R_rtcorr/data/sd6/hist_hoRAc33_PIG0_SF0c53.json'],
                        c3=D + '/R8C_confirm/data/cult/c3_uniform_d3_p0.0005.json', finj3=0.0934,
                        c5=D + '/R8C_confirm/data/cult/c3_uniform_d5_p0.0005.json', finj5=0.0936),
    ('SI1000', 5e-4): dict(ours=[D + '/ORCH/cc/histSF0c53_siR25.json', D + '/R12R_rtcorr/data/histSF0c53_R2_5.json'],
                           c3=D + '/R8C_confirm/data/cult/c3_SI1000_d3_p0.0005.json', finj3=0.077,
                           c5=D + '/R8C_confirm/data/cult/c3_SI1000_d5_p0.0005.json', finj5=0.077),
    # 1e-3: reported cultivation cuts, Y at 1e-5 / 3e-6 / 1e-6 (None = not reached). f_inj from GOAL.md's folds
    # (uniform 0.395 -> 0.481, SI1000 0.411 -> 0.483). d1 = 5 shares the injection, and at 5e-4 its f_inj equals d1 = 3's.
    ('SD6', 1e-3): dict(ours=[D + '/ORCH/cc/hist_sd6I3_PIG0_SF0c53.json', D + '/R12R_rtcorr/data/sd6/hist_ho1e3_PIG0_SF0c53.json'],
                        c3pts=(0.395, None, None), c5pts=(0.050, 0.050, 0.045), finj3=1 - 0.395 / 0.481, finj5=1 - 0.395 / 0.481),
    ('SI1000', 1e-3): dict(ours=[D + '/ORCH/cc/histSF0c53_siP3.json', D + '/R12R_rtcorr/data/histSF0cap53_P_1e3.json'],
                           c3pts=(0.411, 0.292, None), c5pts=(0.033, 0.032, 0.031), finj3=1 - 0.411 / 0.483, finj5=1 - 0.411 / 0.483),
}


def curve_ours(fs):
    S = [json.load(open(f)) for f in fs]; acc = {}
    for s in S:
        for b, n, k, sb in s['arms'][ARM]['bins']:
            e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += sb
    bins = sorted(acc)
    return dict(nt=sum(s['n_total'] for s in S), ncp=sum(s['n_cprep'] for s in S), V=sum(s['arms'][ARM]['V'] for s in S),
                n=np.array([acc[b][0] for b in bins], float), k=np.array([acc[b][1] for b in bins], float),
                sb=np.array([acc[b][2] for b in bins], float), files=fs)


def curve_cult(f):
    s = json.load(open(f)); acc = {}
    for b, n, k, sb in s['bins']:
        e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += sb
    bins = sorted(acc, reverse=True)
    return dict(nt=s['n_total'], ncp=0, V=s['EV'] * s['n_total'] if s.get('EV') else None,
                n=np.array([acc[b][0] for b in bins], float), k=np.array([acc[b][1] for b in bins], float),
                sb=np.array([acc[b][2] for b in bins], float), files=[f])


def cum(c):
    N = np.cumsum(c['n']); K = np.cumsum(c['k']); P = np.cumsum(c['sb']) / N
    return N, K, P, ul(K) / N


def y_at(c, t):
    N, K, P, Ph = cum(c)
    ok = np.flatnonzero(P <= t)
    if not len(ok):
        return None
    j = ok[-1]
    return dict(Y=N[j] / c['nt'], k=int(K[j]), n=int(N[j]), P=P[j], P_hi=Ph[j], Vout=c['V'] / N[j] if c['V'] else None)


def at_yield(c, Y):
    N, K, P, Ph = cum(c)
    j = int(np.searchsorted(N, Y * c['nt']))
    if j >= len(N):
        return None
    return dict(Y=N[j] / c['nt'], k=int(K[j]), n=int(N[j]), P=P[j], P_hi=Ph[j])


def btest(a, b):
    m = a['k'] + b['k']
    return float(binom.cdf(a['k'], m, a['n'] / (a['n'] + b['n']))) if m else 1.0


def style(ax):
    ax.set_facecolor(SURF)
    for s in ('top', 'right'):
        ax.spines[s].set_visible(False)
    for s in ('left', 'bottom'):
        ax.spines[s].set_color(INK2); ax.spines[s].set_linewidth(0.8)
    ax.tick_params(colors=INK2, labelcolor=INK2, labelsize=8.5, width=0.8)
    ax.grid(True, which='major', color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def xy(c, folded=False, finj=None):
    N, K, P, Ph = cum(c)
    m = N >= MIN_KEPT
    if not folded:
        Y = N / c['nt']
    elif finj is not None:
        Y = N / c['nt'] / (1 - finj)
    else:
        Y = N / (c['nt'] - c['ncp'])
    return Y[m], P[m], Ph[m]


def draw_curve(ax, c, color, folded=False, finj=None, lw=1.6):
    Y, P, Ph = xy(c, folded, finj)
    ax.fill_between(Y, P, Ph, color=color, alpha=0.14, lw=0, zorder=2)
    ax.plot(Y, P, color=color, lw=lw, solid_capstyle='round', zorder=3)
    return Y, P


def cross(Y, P, t):
    """yield where the curve first reaches P >= t (places direct labels and the zoom window)"""
    i = np.flatnonzero(P >= t)
    return Y[i[0]] if len(i) else Y[-1]


def zoom(ax, axz, cs, S, folded):
    """the targets' neighbourhood at 5e-4 on its own axes, ours and cultivation d1 = 3 only"""
    lo, hi = 3e-7, 3e-5
    curves = [(cs['ours'], C_OURS, None), (cs['c3'], C_C3, S['finj3'])]
    xs = [xy(c, folded, f) for c, _, f in curves]
    x0 = min(cross(Y, P, lo) for Y, P, _ in xs) - 0.012
    x1 = max(cross(Y, P, hi) for Y, P, _ in xs) + 0.012
    for t in TG:
        axz.axhline(t, color=INK2, lw=0.7, ls=':', zorder=1)
    for c, col, f in curves:
        draw_curve(axz, c, col, folded, f)
    axz.set_yscale('log'); axz.set_ylim(lo, hi); axz.set_xlim(x0, x1)
    axz.minorticks_off(); axz.set_yticks(TG); axz.set_yticklabels([TG_TEX[t] for t in TG])
    (Yo, Po, _), (Yc, Pc, _) = xs
    yo, yc = cross(Yo, Po, 1.5e-5), cross(Yc, Pc, 1.5e-5)
    if yo >= yc:
        axz.text(yo + 0.004, 1.5e-5, 'ours', color=INK, fontsize=8.5, ha='left', va='center')
    else:
        axz.text(yo - 0.004, 1.5e-5, 'ours', color=INK, fontsize=8.5, ha='right', va='center')
    i = np.flatnonzero(Pc >= lo)[0]
    axz.text(Yc[i], Pc[i] * 1.5, r'cultivation $d_1=3$', color=INK, fontsize=8.5, ha='left', va='bottom')
    ax.add_patch(plt.Rectangle((x0, lo), x1 - x0, hi - lo, fill=False, ec=INK2, lw=0.8, zorder=5))
    ax.text(x0, hi * 1.15, 'zoom', color=INK2, fontsize=7.5, ha='left', va='bottom')


def fig_yield(C, out, folded=False):
    plt.rcParams.update({'font.size': 9, 'mathtext.fontset': 'dejavusans'})
    fig, axs = plt.subplots(2, 3, figsize=(14, 7.8), facecolor=SURF, gridspec_kw=dict(width_ratios=(1, 0.85, 1)))
    for i, noise in enumerate(('SD6', 'SI1000')):
        for j, p in enumerate((5e-4, 1e-3)):
            ax = axs[i, 0 if j == 0 else 2]; style(ax); S = SET[(noise, p)]; cs = C[(noise, p)]
            for t in TG:
                ax.axhline(t, color=INK2, lw=0.7, ls=':', zorder=1)
            Yo, Po = draw_curve(ax, cs['ours'], C_OURS, folded)
            note = 'ours %.1fM attempts' % (cs['ours']['nt'] / 1e6)
            if 'c3' in cs:
                Y3, P3 = draw_curve(ax, cs['c3'], C_C3, folded, S['finj3'])
                Y5, P5 = draw_curve(ax, cs['c5'], C_C5, folded, S['finj5'])
                ax.text(cross(Y5, P5, 3e-5) + 0.012, 3e-5, r'cultivation $d_1=5$', color=INK, fontsize=8.5, ha='left', va='center')
                ax.text(min(cross(Yo, Po, 1e-4), cross(Y3, P3, 1e-4)) - 0.015, 1e-4, r'ours and $d_1=3$', color=INK, fontsize=8.5,
                        ha='right', va='center')
                axz = axs[i, 1]; style(axz)
                zoom(ax, axz, cs, S, folded)
                axz.set_title('%s,  $p=5\\times10^{-4}$, near the targets' % noise, color=INK, fontsize=10, loc='left', pad=14)
            else:
                ax.text(cross(Yo, Po, 3e-5) + 0.015, 3e-5, 'ours', color=INK, fontsize=8.5, ha='left', va='center')
                f3 = S['finj3'] if folded else 0.0
                f5 = S['finj5'] if folded else 0.0
                for pts, col, f in ((S['c3pts'], C_C3, f3), (S['c5pts'], C_C5, f5)):
                    for t, y in zip(TG, pts):
                        if y is not None:
                            ax.plot([y / (1 - f)], [t], 'o', ms=7, color=col, mec=SURF, mew=1.2, zorder=4)
                y3 = S['c3pts'][0] / (1 - f3)
                if y3 > cross(Yo, Po, 1e-5):
                    ax.text(y3 + 0.012, 1e-5 * 1.2, r'cultivation $d_1=3$', color=INK, fontsize=8, ha='left', va='bottom')
                else:
                    ax.text(y3 - 0.015, 1e-5 * 1.35, r'cultivation $d_1=3$', color=INK, fontsize=8, ha='right', va='bottom')
                ax.text(S['c5pts'][0] / (1 - f5) + 0.02, 1e-5 * 1.35, r'$d_1=5$', color=INK, fontsize=8, ha='left', va='bottom')
                note += ', cultivation as reported cuts (no curve file at this $p$)'
                for t in TG:
                    ax.text(1.005, t, TG_TEX[t], color=INK2, fontsize=7.5, va='center', ha='left',
                            transform=ax.get_yaxis_transform())
            ax.set_yscale('log'); ax.set_ylim(1.5e-7, 3e-4); ax.set_xlim(0, 0.88 if folded else 0.85)
            ax.set_title('%s,  $p=%s$' % (noise, r'5\times10^{-4}' if p == 5e-4 else r'10^{-3}'), color=INK, fontsize=10,
                         loc='left', pad=14)
            ax.text(0.0, 1.01, note, transform=ax.transAxes, color=INK2, fontsize=7.5, va='bottom')
            if j == 0:
                ax.set_ylabel('infidelity $P$ of kept states', color=INK)
    xl = ('restart-folded yield: ours $n/(n_{total}-n_{cprep})$, cultivation $Y/(1-f_{inj})$' if folded
          else 'yield per attempt $Y$ (every abort counted)')
    for j in range(3):
        axs[1, j].set_xlabel(xl if j != 1 else ('restart-folded yield' if folded else 'yield per attempt $Y$'), color=INK)
    h = [Line2D([], [], color=C_OURS, lw=1.6, label='ours'),
         Line2D([], [], color=C_C3, lw=1.6, label='cultivation $d_1=3$'),
         Line2D([], [], color=C_C5, lw=1.6, label='cultivation $d_1=5$'),
         plt.Rectangle((0, 0), 1, 1, color=INK2, alpha=0.18, lw=0, label='band: $P$ up to its 90% Poisson upper limit'),
         Line2D([], [], color=INK2, marker='o', ls='', ms=6, label='reported cut ($10^{-3}$, $P$ at most the target)'),
         Line2D([], [], color=INK2, lw=0.7, ls=':', label='targets')]
    fig.legend(handles=h, loc='lower center', ncol=6, frameon=False, fontsize=8, labelcolor=INK, bbox_to_anchor=(0.5, -0.005))
    t = 'Restart-folded view' if folded else 'Yield per attempt against infidelity'
    fig.suptitle(t + ' as the cut tightens (held-out, growth into $11\\times11$, SF0 cap 53 dB)',
                 color=INK, fontsize=11, x=0.05, ha='left', y=0.995)
    fig.tight_layout(rect=(0, 0.04, 0.99, 0.975))
    for ext in ('png', 'pdf'):
        fig.savefig(out + '.' + ext, dpi=200, facecolor=SURF)
    plt.close(fig)


def fig_p(C, R, out):
    MK = {1e-5: 'o', 3e-6: 's', 1e-6: '^'}
    DX = {1e-5: 1.0, 3e-6: 0.965, 1e-6: 1.035}
    fig, axs = plt.subplots(2, 2, figsize=(10.5, 7.2), facecolor=SURF)
    ps = np.array((5e-4, 1e-3))
    for i, noise in enumerate(('SD6', 'SI1000')):
        ay, ap = axs[i, 0], axs[i, 1]
        for ax in (ay, ap):
            style(ax); ax.set_xscale('log'); ax.set_xlim(3.5e-4, 2.6e-3)
            ax.set_xticks([5e-4, 1e-3, 2e-3]); ax.set_xticklabels([r'$5\times10^{-4}$', r'$10^{-3}$', r'$2\times10^{-3}$'])
            ax.minorticks_off()
            ax.axvspan(1.6e-3, 2.6e-3, color=GRID, alpha=0.5, lw=0, zorder=0)
            ax.text(2.0e-3, 0.5, 'to come', transform=ax.get_xaxis_transform(), color=INK2, fontsize=8, ha='center', rotation=90)
        none = False
        for t in TG:
            yo = [R[(noise, p)]['ours'][t]['Y'] if R[(noise, p)]['ours'][t] else np.nan for p in ps]
            yc = [np.nan if R[(noise, p)]['c3'][t] is None else R[(noise, p)]['c3'][t] for p in ps]
            ay.plot(ps * 0.985, yo, color=C_OURS, marker=MK[t], ms=7, mec=SURF, mew=1.0, lw=1.5)
            ay.plot(ps * 1.015, yc, color=C_C3, marker=MK[t], ms=7, mec=SURF, mew=1.0, lw=1.5, ls='--')
            for p, v in zip(ps, yc):
                if np.isnan(v):
                    ay.plot([p * DX[t]], [0.03], marker=MK[t], ms=7, mfc='none', mec=C_C3, mew=1.3, ls='')
                    none = True
        if none:
            ay.text(1.12e-3, 0.03, 'open: cultivation\ndoes not reach it', color=INK2, fontsize=7.5, va='center')
        ay.set_ylim(0, 0.8); ay.set_ylabel('yield per attempt at target $P$', color=INK)
        ay.set_title('%s: yield at each target' % noise, color=INK, fontsize=10, loc='left')
        for t in TG:
            pts = [(p, R[(noise, p)]['matched'].get(t)) for p in ps]
            pts = [(p, m) for p, m in pts if m is not None]
            if not pts:
                continue
            # ours: central P with a bar up to P90, or the limit alone when the cut keeps no failure
            cen = [(p, m['ours']) for p, m in pts if m['ours']['k'] > 0]
            if cen:
                x = np.array([p for p, _ in cen]) * 0.97
                po = np.array([o['P'] for _, o in cen]); ph = np.array([o['P_hi'] for _, o in cen])
                ap.errorbar(x, po, yerr=[np.zeros(len(po)), ph - po], color=C_OURS, marker=MK[t], ms=7, mec=SURF, mew=1.0,
                            lw=1.5, capsize=0, elinewidth=1.0)
            for p, m in pts:
                if m['ours']['k'] == 0:
                    ap.annotate('', xy=(p * 0.97, m['ours']['P_hi'] / 2.5), xytext=(p * 0.97, m['ours']['P_hi']),
                                arrowprops=dict(arrowstyle='->', color=C_OURS, lw=1.2))
                    ap.plot([p * 0.97], [m['ours']['P_hi']], marker=MK[t], ms=7, mfc='none', mec=C_OURS, mew=1.3, ls='')
            x = np.array([p for p, _ in pts]) * 1.03
            pc = np.array([m['cult']['P'] for _, m in pts]); pch = np.array([m['cult']['P_hi'] for _, m in pts])
            ap.errorbar(x, pc, yerr=[np.zeros(len(pc)), np.maximum(pch - pc, 0)], color=C_C3, marker=MK[t], ms=7, mec=SURF,
                        mew=1.0, lw=1.5, ls='--', capsize=0, elinewidth=1.0)
        ap.set_yscale('log'); ap.set_ylim(5e-8, 1e-4)
        ap.set_ylabel("$P$ at cultivation's yield for each target", color=INK)
        ap.set_title("%s: infidelity at cultivation's yields" % noise, color=INK, fontsize=10, loc='left')
        if i == 1:
            ay.set_xlabel('physical error rate $p$', color=INK); ap.set_xlabel('physical error rate $p$', color=INK)
    h = [Line2D([], [], color=C_OURS, lw=1.5, label='ours'), Line2D([], [], color=C_C3, lw=1.5, ls='--', label='cultivation $d_1=3$')]
    h += [Line2D([], [], color=INK2, marker=MK[t], ls='', ms=7, label='target ' + TG_TEX[t]) for t in TG]
    h += [Line2D([], [], color=INK2, lw=1.0, label='bar: up to the 90% Poisson upper limit'),
          Line2D([], [], color=INK2, marker='o', mfc='none', ls='', ms=7, label='no failure kept: 90% limit only')]
    fig.legend(handles=h, loc='lower center', ncol=4, frameon=False, fontsize=8, labelcolor=INK, bbox_to_anchor=(0.5, -0.005))
    fig.suptitle('Against the physical error rate: two points only ($5\\times10^{-4}$ and $10^{-3}$), $2\\times10^{-3}$ to come.'
                 '\nCultivation at $10^{-3}$ is its reported cuts, so its $P$ there is at most the target.',
                 color=INK, fontsize=10.5, x=0.06, ha='left', y=0.995)
    fig.tight_layout(rect=(0, 0.07, 1, 0.975))
    for ext in ('png', 'pdf'):
        fig.savefig(out + '.' + ext, dpi=200, facecolor=SURF)
    plt.close(fig)


def main():
    C, R, lines = {}, {}, []
    for (noise, p), S in SET.items():
        cs = {'ours': curve_ours(S['ours'])}
        r = {'ours': {t: y_at(cs['ours'], t) for t in TG}, 'c3': {}, 'matched': {}}
        if 'c3' in S:
            cs['c3'] = curve_cult(S['c3']); cs['c5'] = curve_cult(S['c5'])
            for t in TG:
                e = y_at(cs['c3'], t)
                r['c3'][t] = e['Y'] if e else None
                if e:
                    a, b = at_yield(cs['ours'], round(e['Y'], 4)), at_yield(cs['c3'], round(e['Y'], 4))
                    r['matched'][t] = dict(Y=e['Y'], ours=a, cult=b, p_one=btest(a, b))
        else:
            for t, y in zip(TG, S['c3pts']):
                r['c3'][t] = y
                if y is not None:
                    a = at_yield(cs['ours'], y)
                    r['matched'][t] = dict(Y=y, ours=a, cult=dict(P=t, P_hi=t), p_one=None)
        C[(noise, p)] = cs; R[(noise, p)] = r
        o = cs['ours']
        lines.append('%s p=%g  ours %.2fM attempts, n_cprep %d, files %s' % (noise, p, o['nt'] / 1e6, o['ncp'],
                     ', '.join(os.path.relpath(f, D) for f in o['files'])))
        for t in TG:
            e = r['ours'][t]
            fo = e['n'] / (o['nt'] - o['ncp']) if e else None
            lines.append('   Y@%-6g ours %s   cultivation d1=3 %s' % (
                t, ('%.4f (k%d, P %.2e, P90 %.1e, V/out %.0f) restart %.4f' % (e['Y'], e['k'], e['P'], e['P_hi'], e['Vout'], fo)) if e else 'none',
                ('%.4f' % r['c3'][t]) if r['c3'][t] is not None else 'none'))
        for t, m in r['matched'].items():
            pv = ('p %.2g' % m['p_one']) if m['p_one'] is not None else 'reported cut, P <= target'
            lines.append("   at cultivation's Y %.4f (its %g row): ours P %.2e (k%d, P90 %.1e) vs %.2e, %s" % (
                m['Y'], t, m['ours']['P'], m['ours']['k'], m['ours']['P_hi'], m['cult']['P'], pv))
    open(HERE + '/numbers.txt', 'w').write('\n'.join(lines) + '\n')
    print('\n'.join(lines))
    fig_yield(C, HERE + '/yield_vs_infidelity')
    fig_yield(C, HERE + '/yield_vs_infidelity_folded', folded=True)
    fig_p(C, R, HERE + '/vs_p_sketch')


if __name__ == '__main__':
    main()
