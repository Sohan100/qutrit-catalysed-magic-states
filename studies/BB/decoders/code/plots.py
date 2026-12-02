"""Figures for REPORT.md from results.csv, soft_free.csv and soft_gap.csv.

  python plots.py      writes fig_ler.png, fig_time.png, fig_soft.png in the decoders folder
"""
import sys
sys.dont_write_bytecode = True
import csv
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import matplotlib.ticker

D = os.environ.get('BBDEC_DIR', '@QCAT_ROOT@/studies/BB/decoders')
COL = {'gari': '#1b9e77', 'relay': '#d95f02', 'tess': '#7570b3', 'beam64': '#e7298a', 'bposd': '#66a61e',
       'bplsd': '#e6ab02', 'relay1': '#a6761d', 'beam8': '#666666', 'relay_alt': '#bbbbbb', 'gari8': '#80cdc1'}
LAB = {'gari': 'GARI-NMS (joint XYZ)', 'relay': 'Relay-BP-5', 'tess': 'Tesseract, split DEM',
       'beam64': 'beam64', 'bposd': 'BP-OSD-CS10', 'bplsd': 'BP-LSD-0', 'relay1': 'Relay-BP-1',
       'beam8': 'beam8', 'relay_alt': 'Relay-BP-5 alt. interval', 'gari8': 'GARI-NMS, 8 members'}


def px(ax):
    ax.set_xscale('log')
    ax.set_xlim(4e-4, 5e-3)
    ax.set_xticks([5e-4, 1e-3, 2e-3, 3e-3, 4e-3])
    ax.set_xticklabels(['5e-4', '1e-3', '2e-3', '3e-3', '4e-3'])
    ax.xaxis.set_minor_locator(matplotlib.ticker.NullLocator())


def rows(name):
    p = os.path.join(D, name)
    return list(csv.DictReader(open(p))) if os.path.exists(p) else []


def fig_ler():
    R = [r for r in rows('results.csv') if r['basis'] == 'Z']
    fig, axs = plt.subplots(2, 2, figsize=(11, 8.5))
    for i, code in enumerate(('72', '144')):
        for j, noise in enumerate(('SD6', 'SI1000')):
            ax = axs[i, j]
            for dec in COL:
                pts = sorted([r for r in R if r['code'] == code and r['noise'] == noise and r['decoder'] == dec],
                             key=lambda r: float(r['p']))
                if not pts:
                    continue
                p = np.array([float(r['p']) for r in pts])
                y = np.array([float(r['LER_round']) for r in pts])
                lo = np.array([float(r['LER_round_lo']) for r in pts])
                hi = np.array([float(r['LER_round_hi']) for r in pts])
                ok = y > 0
                ax.errorbar(p[ok], y[ok], yerr=[y[ok] - lo[ok], hi[ok] - y[ok]], marker='o', ms=4, capsize=2,
                            color=COL[dec], label=LAB[dec])
                if (~ok).any():
                    ax.plot(p[~ok], hi[~ok], 'v', color=COL[dec], ms=6, alpha=0.7)
            px(ax)
            ax.set_yscale('log')
            ax.set_title('[[%s]] %s, memory Z, %s rounds' % ({'72': '72,12,6', '144': '144,12,12'}[code], noise,
                                                            {'72': 6, '144': 12}[code]))
            ax.set_xlabel('physical error rate p')
            ax.set_ylabel('block logical error per round')
            ax.grid(True, which='both', alpha=0.3)
    axs[0, 0].legend(fontsize=7, loc='lower right')
    fig.text(0.5, 0.005, 'Triangles: 95% upper bounds where a decoder had no failures.', ha='center', fontsize=8)
    fig.tight_layout()
    fig.savefig(os.path.join(D, 'fig_ler.png'), dpi=130)


def fig_time():
    R = [r for r in rows('results.csv') if r['basis'] == 'Z']
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.2))
    for i, code in enumerate(('72', '144')):
        ax = axs[i]
        for dec in COL:
            for noise, ls in (('SD6', '-'), ('SI1000', '--')):
                pts = sorted([r for r in R if r['code'] == code and r['noise'] == noise and r['decoder'] == dec],
                             key=lambda r: float(r['p']))
                if not pts:
                    continue
                ax.plot([float(r['p']) for r in pts], [float(r['cpu_ms_per_shot']) for r in pts], ls, marker='o',
                        ms=3, color=COL[dec], label=LAB[dec] if noise == 'SD6' else None)
        px(ax)
        ax.set_yscale('log')
        ax.set_xlabel('physical error rate p')
        ax.set_ylabel('CPU ms per shot (one core, mean)')
        ax.set_title('[[%s]], solid SD6, dashed SI1000' % {'72': '72,12,6', '144': '144,12,12'}[code])
        ax.grid(True, which='both', alpha=0.3)
    axs[0].legend(fontsize=7)
    fig.tight_layout()
    fig.savefig(os.path.join(D, 'fig_time.png'), dpi=130)


def fig_soft():
    G = rows('soft_gap.csv')
    F = rows('soft_free.csv')
    pts = sorted(set((r['code'], r['noise'], r['p']) for r in G))
    if not pts:
        return
    fig, axs = plt.subplots(1, len(pts), figsize=(5.2 * len(pts), 4.2), squeeze=False)
    for k, (code, noise, p) in enumerate(pts):
        ax = axs[0, k]
        for dec, score, src, ls in (('relay', 'forced_gap', G, '-'), ('gari', 'forced_gap', G, '-'),
                                    ('tess', 'forced_gap', G, '-'), ('bposd', 'forced_gap', G, '-'),
                                    ('relay', 'iters', F, ':'), ('gari', 'iters', F, ':'), ('relay', 'exact_gap', G, '-.'),
                                    ('relay', 'weight', F, '--')):
            sel = [r for r in src if r['code'] == code and r['noise'] == noise and r['p'] == p and r['decoder'] == dec
                   and r['score'] == score and r.get('event', 'fail0') == 'fail0' and r.get('basis', 'Z') == 'Z']
            if not sel:
                continue
            N = float(sel[0]['N']) if src is G else float(sel[0]['shots'])
            if src is G:
                x = np.array([max(float(r['reject_actual']), 1e-5) for r in sel])
                kf = np.array([float(r['kept_fail']) for r in sel])
            else:
                x = np.array([max(float(r['reject']), 1e-5) for r in sel])
                kf = np.array([float(r['kept_fail_obs0']) for r in sel])
            kept = N * (1 - np.minimum(x, 0.999))
            y = np.where(kf > 0, kf / kept, 3.0 / kept)
            ok = kf > 0
            ax.plot(x[ok], y[ok], ls, marker='o', ms=3, color=COL.get(dec, 'k'),
                    label='%s, %s' % (LAB.get(dec, dec), score.replace('_', ' ')))
            if (~ok).any():
                ax.plot(x[~ok], y[~ok], 'v', ms=5, color=COL.get(dec, 'k'))
        ax.set_xscale('log')
        ax.set_yscale('log')
        ax.set_xlabel('fraction of shots rejected')
        ax.set_ylabel('logical-0 failure per shot among kept shots')
        ax.text(0.98, 0.98, 'triangles: no kept failure, 95% upper bound', transform=ax.transAxes, fontsize=7, ha='right', va='top')
        ax.set_title('[[%s]] %s p=%s' % ({'72': '72,12,6', '144': '144,12,12'}[code], noise, p))
        ax.grid(True, which='both', alpha=0.3)
        ax.legend(fontsize=6)
    fig.tight_layout()
    fig.savefig(os.path.join(D, 'fig_soft.png'), dpi=130)


if __name__ == '__main__':
    fig_ler()
    fig_time()
    fig_soft()
    print('figures written')
