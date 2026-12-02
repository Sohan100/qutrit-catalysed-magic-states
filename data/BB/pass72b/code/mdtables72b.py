"""Markdown tables of the pass72b production for REPORT.md: first-stage statistics per point and the boards.

    python mdtables72b.py
"""
import glob
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
P = os.path.normpath(os.path.join(HERE, '..'))
D = os.path.join(P, 'out', 'prod')
DB = 10.0 / np.log(10.0)
POINTS = [('SD6', '0.0005'), ('SD6', '0.001'), ('SI1000', '0.0005'), ('SI1000', '0.001')]


def stage_stats(noise, p, g_op=30.0):
    acc = fa = fb = val = valb = gf = 0
    unf_a, unf_b = [], []
    cpu1 = cpu1b = 0.0
    for f in sorted(glob.glob(os.path.join(D, 'p72b.%s.%s.s*.dec.npz' % (noise, p)))):
        st = f[:-8]
        z = np.load(f)
        bad = 1 - z['F'] > 1e-6
        s1 = np.load(st + '.stage1.npz')
        fl = s1['flag'].astype(bool)
        flb = fl.copy()
        if os.path.exists(st + '.stage1b.npz'):
            b = np.load(st + '.stage1b.npz')
            flb |= b['disagree'].astype(bool)
            cpu1b += float(b['cpu'].sum())
        cpu1 += float(np.nansum(s1['cpu']))
        acc += len(fl)
        fa += int(fl.sum())
        fb += int(flb.sum())
        if os.path.exists(st + '.valgap.npz'):
            v = np.load(st + '.valgap.npz')
            val += len(v['rows'])
            valb += int((v['gap'] * DB < g_op).sum())
        gf += int(bad.sum())
        if os.path.exists(st + '.failgap.npz'):
            fg = np.load(st + '.failgap.npz')
            gmap = dict(zip(fg['rows'].tolist(), (fg['gap'] * DB).tolist()))
            for r in np.flatnonzero(bad):
                g = gmap.get(int(r), np.nan)
                if not fl[r]:
                    unf_a.append(round(g, 1))
                if not flb[r]:
                    unf_b.append(round(g, 1))
    return dict(acc=acc, flag_a=fa, flag_b=fb, val=val, val_below=valb, gari_fail=gf, unflagged_a=unf_a,
                unflagged_b=unf_b, cpu_stage1=cpu1 / max(1, acc), cpu_stage1b=cpu1b / max(1, acc))


def fmt(c):
    if c is None:
        return 'none'
    if c['k']:
        return '%.4f, k=%d, $P=%.1e$, cut %.1f dB' % (c['Y'], c['k'], c['P'], c['cut_dB'])
    return '%.4f, k=0, $P_{90}=%.1e$, cut %.1f dB' % (c['Y'], c['P90'], c['cut_dB'])


def main():
    out = {}
    print('| point | accepted | flagged, rule a | flagged, rule b | unflagged validation shots below 30 dB | GARI failures | unflagged failures, rule a (full gaps, dB) | unflagged failures, rule b | stage 1 s per shot | stage 1b s per shot |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for noise, p in POINTS:
        try:
            s = stage_stats(noise, p)
        except FileNotFoundError as e:
            print('| %s %s | missing %s |' % (noise, p, e))
            continue
        out[(noise, p)] = s
        print('| %s %s | %d | %d (%.2f%%) | %d (%.2f%%) | %d of %d | %d | %d %s | %d %s | %.2f | %.2f |' % (
            noise, p, s['acc'], s['flag_a'], 100.0 * s['flag_a'] / max(1, s['acc']), s['flag_b'],
            100.0 * s['flag_b'] / max(1, s['acc']), s['val_below'], s['val'], s['gari_fail'], len(s['unflagged_a']),
            s['unflagged_a'][:6], len(s['unflagged_b']), s['unflagged_b'][:6], s['cpu_stage1'], s['cpu_stage1b']))
    print()
    print('| point | rule | attempts | accepted | loosest cut: yield, failures, P | P <= 1e-5 | 3e-6 | 1e-6 | qudit-rounds per attempt | per output, loosest |')
    print('|---|---|---|---|---|---|---|---|---|---|')
    for noise, p in POINTS:
        for rule in ('a', 'b'):
            f = os.path.join(D, 'board_%s.%s.%s.json' % (rule, noise, p))
            if not os.path.exists(f):
                continue
            b = json.load(open(f))
            print('| %s %s | %s | %d | %d | %s | %s | %s | %s | %.0f | %.0f |' % (
                noise, p, rule, b['N'], b['info']['n_acc'], fmt(b['loose']), fmt(b.get('1e-05')), fmt(b.get('3e-06')),
                fmt(b.get('1e-06')), b['V'] / b['N'], b['loose']['V_out']))
    json.dump({'%s %s' % k: v for k, v in out.items()}, open(os.path.join(D, 'stage_stats.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
