"""Markdown tables for REPORT.md from the outputs of studies/BB/pass72 (boards, calibration, validation samples, single
faults, pairs, noiseless checks, costs).   python mdtables72.py"""
import glob
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
P72 = os.path.normpath(os.path.join(HERE, '..'))
DB = 10 / np.log(10)
POINTS = [('SD6', '0.0005'), ('SD6', '0.001'), ('SI1000', '0.0005'), ('SI1000', '0.001')]
LBL = {'0.0005': '$5\\times10^{-4}$', '0.001': '$10^{-3}$'}


def e(x):
    m, k = ('%.1e' % x).split('e')
    return '$%s\\times10^{%d}$' % (m, int(k))


def cell(c):
    if c is None:
        return 'none'
    if c['k'] == 0:
        return '%.4f, k=0, $P_{90}$ %s' % (c['Y'], e(c['P90']))
    return '%.4f, k=%d, P %s' % (c['Y'], c['k'], e(c['P']))


def boards():
    import sys
    sys.path.insert(0, HERE)
    from tables72 import SURFACE, CULT, cult_ev
    EV = cult_ev()
    print(r'| setting | rule | attempts | loosest cut: yield, P | $P\le10^{-5}$ | $3\times10^{-6}$ | $10^{-6}$ | qudit-rounds per output at the loosest cut |')
    print('|---|---|---|---|---|---|---|---|')
    for n, p in POINTS:
        for rule in ('a', 'b'):
            f = os.path.join(P72, 'out', 'prod', 'board_%s.%s.%s.json' % (rule, n, p))
            if not os.path.exists(f):
                continue
            b = json.load(open(f))
            L = b['loose']
            print('| %s %s, native pass | %s | %d | %.4f, k=%d, P %s | %s | %s | %s | %.3g |' % (
                n, LBL[p], rule, b['N'], L['Y'], L['k'], e(L['P']), cell(b['1e-05']), cell(b['3e-06']),
                cell(b['1e-06']), L['V_out']))
        key = (n, float(p))
        sy, sk, sv = SURFACE[key]
        print('| %s %s, surface design | | | | %.4f, k=%d | %.4f, k=%d | %.4f, k=%d | %s |' % (
            n, LBL[p], sy[0], sk[0], sy[1], sk[1], sy[2], sk[2], sv))
        cy = CULT[key]
        cv = ' / '.join('none' if y is None else '%.3g' % (EV[key] / y) for y in cy)
        print('| %s %s, cultivation $d_1=3$ | | | | %s | %s | %s | %s at the three targets |' % (
            n, LBL[p], *['none' if y is None else '%.4f' % y for y in cy], cv))


def calib():
    s = json.load(open(os.path.join(P72, 'out', 'cal', 'calib_summary.json')))
    print('| point | calibration rows (GARI failures + random) | full gap below $G_{\\rm op}$ | of them GARI failures | flagged by stage 1 | misses | gaps of the GARI failures, dB | random rows: lowest gap, 5th percentile, median, dB |')
    print('|---|---|---|---|---|---|---|---|')
    for pt in s['points']:
        q = pt['random_full_gap_quantiles_dB']
        print('| %s %s | %d (%d + %d) | %d | %d | %d | %d | %s | %.1f, %.1f, %.1f |' % (
            pt['noise'], LBL['0.0005' if pt['p'] == 0.0005 else '0.001'],
            pt['rows'], pt['failures'], pt['random_sample'], pt['full_gap_below_Gop'], pt['full_gap_below_Gop_failures'],
            pt['flagged'], pt['misses'], ', '.join('%.1f' % x for x in pt['failures_full_gap_dB']), q[0], q[2], q[3]))


def valid():
    print(r'| point | accepted shots | flagged, rule a | flagged, rule b | random unflagged shots checked | of them below 30 dB | GARI failures | unflagged by rule a, of them below 30 dB | unflagged by rule b, of them below 30 dB |')
    print('|---|---|---|---|---|---|---|---|---|')
    for n, p in POINTS:
        acc = fa = fb = nv = vmiss = nfail = ua = uam = ub = ubm = 0
        for f in sorted(glob.glob(os.path.join(P72, 'out', 'prod', 'p72.%s.%s.s*.stage1.npz' % (n, p)))):
            stem = f[:-11]
            st = np.load(f)
            a = st['flag'].astype(bool)
            b = a.copy()
            if os.path.exists(stem + '.stage1b.npz'):
                b |= np.load(stem + '.stage1b.npz')['disagree'].astype(bool)
            acc += len(a)
            fa += int(a.sum())
            fb += int(b.sum())
            if os.path.exists(stem + '.valgap.npz'):
                v = np.load(stem + '.valgap.npz')
                nv += len(v['rows'])
                vmiss += int((v['gap'] * DB < 30).sum())
            z = np.load(stem + '.dec.npz')
            fr = np.flatnonzero(1 - z['F'] > 1e-6)
            nfail += len(fr)
            if os.path.exists(stem + '.failgap.npz'):
                o = np.load(stem + '.failgap.npz')
                gd = dict(zip(o['rows'].tolist(), (o['gap'] * DB).tolist()))
                for r in fr:
                    if not a[r]:
                        ua += 1
                        uam += int(gd.get(int(r), np.inf) < 30)
                    if not b[r]:
                        ub += 1
                        ubm += int(gd.get(int(r), np.inf) < 30)
        print('| %s %s | %d | %d (%.2f%%) | %d (%.2f%%) | %d | %d | %d | %d, %d | %d, %d |' % (
            n, LBL[p], acc, fa, 100.0 * fa / max(1, acc), fb, 100.0 * fb / max(1, acc), nv, vmiss, nfail, ua, uam, ub, ubm))


def single():
    print('| PIR | faults | no detector, $F=1$ | decoded right | aborted | catalyst rule | $\\lambda\\ne1$ | wrong |')
    print('|---|---|---|---|---|---|---|---|')
    for n, p in POINTS:
        z = np.load(os.path.join(P72, 'out', 'single', 'sf.%s.%s.npz' % (n, p)))
        st, F = z['status'], z['F']
        bad = (st <= 1) & (1 - F > 1e-6)
        print('| %s %s | %d | %d | %d | %d | %d | %d | %d |' % (n, LBL[p], len(st), (st == 0).sum(), ((st == 1) & ~bad).sum(),
                                                             (st == 2).sum(), (st == 3).sum(), (st == 4).sum(), bad.sum()))


def pairs():
    print('| PIR | test | pairs | shots | accepted shots | wrong | gaps of the wrong shots, dB |')
    print('|---|---|---|---|---|---|---|')
    for f in sorted(glob.glob(os.path.join(P72, 'out', 'pairs', 'pairs.*.0.001.json'))):
        r = json.load(open(f))
        fg = f[:-5] + '.failgaps.json'
        gaps = sorted(set(g for x in json.load(open(fg)) for g in x['gap_dB'])) if os.path.exists(fg) else []
        for kind in ('window', 'random'):
            x = r[kind]
            print('| %s | %s | %d | %d | %d | %d | %s |' % (r['pir'], kind, x['lists'], x['shots'], x['ok'], x['wrong'],
                                                         ', '.join('%.1f' % g for g in gaps) if (kind == 'random' and x['wrong']) else ''))


def costs():
    print('| point | engine, attempts per s | GARI-NMS-8, two runs, ms per accepted shot | stage 1, s per accepted shot | stage 1b, s per accepted shot | Tesseract, s per flagged shot |')
    print('|---|---|---|---|---|---|')
    for n, p in POINTS:
        rate, gms, s1, s1b, ts = [], [], [], [], []
        for f in sorted(glob.glob(os.path.join(P72, 'out', 'prod', 'p72.%s.%s.s*.engine.json' % (n, p)))):
            a = json.loads(open(f).read().replace('\n', ''))['agg']
            rate.append(a['shots'] / a['seconds'])
            stem = f[:-12]
            z = np.load(stem + '.dec.npz')
            gms.append(1e3 * float(z['t_gari']) / len(z['F']))
            if os.path.exists(stem + '.stage1.npz'):
                s = np.load(stem + '.stage1.npz')
                if s['cpu'].any():
                    s1.append(float(s['cpu'].mean()))
            if os.path.exists(stem + '.stage1b.npz'):
                s1b.append(float(np.load(stem + '.stage1b.npz')['cpu'].mean()))
            for gf in (stem + '.gap.npz', stem + '.gapb.npz'):
                if os.path.exists(gf):
                    ts += list(np.load(gf)['cpu'].sum(axis=1))
        print('| %s %s | %.0f | %.0f | %s | %s | %.1f |' % (n, LBL[p], np.mean(rate), np.mean(gms),
                                                           ('%.2f' % np.mean(s1)) if s1 else 'off',
                                                           ('%.2f' % np.mean(s1b)) if s1b else 'off',
                                                           np.mean(ts) if ts else float('nan')))


def noiseless():
    f = os.path.join(P72, 'logs', 'noiseless.log')
    if not os.path.exists(f):
        return
    print('| PIR | shots | engine violations | engine min $F$ | catalyst rule accepts | mirror syndromes nonzero | GARI corrections | min $F$ after decoding | forced gap of the zero syndrome |')
    print('|---|---|---|---|---|---|---|---|---|')
    for l in open(f):
        try:
            d = json.loads(l)
        except ValueError:
            continue
        print('| %s | %d | %d | %.16f | %d | %d | %d | %.16f | %.1f dB |' % (
            d['pir'], d['rows'], d['engine_violations'], d['engine_min_F'], d['catalyst_rule_ok'],
            d['mirror_syndrome_nonzero'], d['gari_correction_nonzero'], d['min_F_decoded'], d['tesseract_gap_zero_syndrome_dB']))


if __name__ == '__main__':
    for fn in (boards, calib, valid, single, pairs, costs, noiseless):
        print('\n### %s\n' % fn.__name__)
        try:
            fn()
        except Exception as ex:
            print('ERROR %r' % ex)
