"""Markdown tables for REPORT.md from the CSV outputs (printed to stdout, pasted into the report)."""
import sys
sys.dont_write_bytecode = True
import csv
import os
from collections import defaultdict

D = os.environ.get('BBDEC_DIR', '@QCAT_ROOT@/studies/BB/decoders')
ORDER = ['gari', 'gari8', 'tess', 'relay', 'relay_alt', 'beam64', 'beam8', 'bposd', 'relay1', 'bplsd']
NAME = {'gari': 'GARI-NMS', 'gari8': 'GARI-NMS-8', 'tess': 'Tesseract, split', 'relay': 'Relay-BP-5',
        'relay_alt': 'Relay-BP-5 alt', 'beam64': 'beam64', 'beam8': 'beam8', 'bposd': 'BP-OSD-CS10',
        'relay1': 'Relay-BP-1', 'bplsd': 'BP-LSD-0'}


def rows(name):
    p = os.path.join(D, name)
    return list(csv.DictReader(open(p))) if os.path.exists(p) else []


def e(x, nd=2):
    x = float(x)
    if x == 0:
        return '0'
    s = '%.*e' % (nd - 1, x)
    m, ex = s.split('e')
    return '%s$\\times10^{%d}$' % (m, int(ex))


def ler_cell(r):
    F = int(r['fail_block'])
    if F == 0:
        return '< %s (0 of %s)' % (e(r['LER_round_hi']), r['shots'])
    return '%s [%s, %s] (%d)' % (e(r['LER_round']), e(r['LER_round_lo']), e(r['LER_round_hi']), F)


def point_tables():
    R = rows('results.csv')
    P = {(r['code'], r['noise'], r['p'], r['basis'], r['decoder']): r for r in rows('paired.csv')}
    pts = sorted(set((r['code'], r['noise'], r['basis'], r['p']) for r in R),
                 key=lambda t: (int(t[0]), t[2] != 'Z', t[1], float(t[3])))
    for code, noise, basis, p in pts:
        sub = {r['decoder']: r for r in R if (r['code'], r['noise'], r['basis'], r['p']) == (code, noise, basis, p)}
        print('\n**[[%s]] %s, memory %s, p = %s, %s rounds.**\n' % (
            {'72': '72,12,6', '144': '144,12,12', '90': '90,8,10'}[code], noise, basis, p,
            list(sub.values())[0]['rounds']))
        print('| Decoder | Shots | Block failure per round [95% CI] (failures) | Logical-0 failures | '
              'Paired ratio to Relay-BP-5 (only-this / only-Relay) | CPU ms per shot |')
        print('|---|---|---|---|---|---|')
        for d in ORDER:
            if d not in sub:
                continue
            r = sub[d]
            pr = P.get((code, noise, p, basis, d))
            if d == 'relay':
                pc = '1'
            elif pr and pr['fail_relay'] != '0':
                pc = '%.2f (%s / %s, p = %s)' % (float(pr['ratio']), pr['dec_only'], pr['relay_only'],
                                                  e(pr['p_value'], 1))
            elif pr:
                pc = 'n/a (%s / %s)' % (pr['dec_only'], pr['relay_only'])
            else:
                pc = ''
            print('| %s | %s | %s | %s | %s | %.3g |' % (NAME.get(d, d), r['shots'], ler_cell(r), r['fail_obs0'],
                                                       pc, float(r['cpu_ms_per_shot'])))


def timing_table():
    R = rows('results.csv')
    t = defaultdict(dict)
    for r in R:
        if r['basis'] != 'Z':
            continue
        t[(r['code'], r['noise'], r['p'])][r['decoder']] = r
    decs = [d for d in ORDER if any(d in v for v in t.values())]
    print('\n| Point | ' + ' | '.join(NAME.get(d, d) for d in decs) + ' |')
    print('|---|' + '---|' * len(decs))
    for k in sorted(t, key=lambda k: (int(k[0]), k[1], float(k[2]))):
        cells = []
        for d in decs:
            r = t[k].get(d)
            cells.append('%.3g / %.3g' % (float(r['cpu_ms_per_shot']), float(r['cpu_ms_p99'])) if r else '')
        print('| [[%s]] %s %s | ' % ({'72': '72,12,6', '144': '144,12,12'}[k[0]], k[1], k[2]) + ' | '.join(cells) + ' |')


def soft_table():
    G = rows('soft_gap.csv')
    F = rows('soft_free.csv')
    pts = sorted(set((r['code'], r['noise'], r['p']) for r in G))
    for code, noise, p in pts:
        title = {'72': '72,12,6', '144': '144,12,12'}[code]
        print()
        print('**Logical-0 failures kept, [[%s]] %s p = %s.**' % (title, noise, p))
        print()
        print('| Decoder and score | 0 | 0.1% | 1% | 10% | 30% |')
        print('|---|---|---|---|---|---|')
        for d in ('gari8', 'gari', 'tess', 'relay', 'bposd'):
            for sc in ('forced_gap', 'forced_gap_osd', 'gap_cascade10'):
                sel = {float(r['reject_target']): r for r in G if (r['code'], r['noise'], r['p'], r['decoder'],
                                                                   r['score'], r['event']) == (code, noise, p, d, sc, 'fail0')}
                if sel:
                    cells = []
                    for rf in (0.0, 0.001, 0.01, 0.1, 0.3):
                        r = sel.get(rf)
                        cells.append('%s (%.2g%%)' % (r['kept_fail'], 100 * float(r['reject_actual'])) if r else '')
                    print('| %s, %s | %s |' % (NAME.get(d, d), sc.replace('_', ' '), ' | '.join(cells)))
            for sc in ('iters', 'weight'):
                sel = {float(r['reject']): r for r in F if (r['code'], r['noise'], r['p'], r['decoder'], r['score'], r['basis'])
                       == (code, noise, p, d, sc, 'Z')}
                if sel:
                    cells = [sel[rf]['kept_fail_obs0'] if rf in sel else '' for rf in (0.0, 0.001, 0.01, 0.1, 0.3)]
                    print('| %s, %s (free) | %s |' % (NAME.get(d, d), sc, ' | '.join(cells)))


if __name__ == '__main__':
    point_tables()
    timing_table()
    soft_table()
