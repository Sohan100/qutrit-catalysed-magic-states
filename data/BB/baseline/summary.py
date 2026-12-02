"""Markdown tables for REPORT.md from results.csv and results_all_decoders.csv.   python summary.py"""
import sys
sys.dont_write_bytecode = True
import csv
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def sci(x):
    if x == 0:
        return '0'
    s = '%.1e' % x
    m, e = s.split('e')
    return r'%s\times10^{%d}' % (m, int(e))


def ler_cell(r):
    k = int(r['errors'])
    if k == 0:
        return r'$<%s$' % sci(float(r['LER_hi']))
    return r'$%s$ (%d)' % (sci(float(r['LER_per_round'])), k)


def load(name):
    return list(csv.DictReader(open(os.path.join(HERE, name))))


def grid_table(rows):
    out = ['| code | noise | $p$ | rounds | shots | errors | LER per round [95% CI] | $P$(det in a round) all / Z '
           '| $P$(silent run) all / Z |', '|---|---|---|---|---|---|---|---|---|']
    for r in rows:
        k = int(r['errors'])
        if k == 0:
            ler = r'$<%s$' % sci(float(r['LER_hi']))
        else:
            ler = r'$%s$ [$%s$, $%s$]' % (sci(float(r['LER_per_round'])), sci(float(r['LER_lo'])),
                                        sci(float(r['LER_hi'])))
        out.append('| %s | %s | %g | %s%s | %s | %d | %s | %.3f / %.3f | %.2e / %.2e |' % (
            r['code'], r['noise'], float(r['p']), r['rounds'], '' if r['basis'] == 'Z' else ' (X basis)',
            r['shots'], k, ler, float(r['P_anydet_round_all']), float(r['P_anydet_round_Z']),
            float(r['P_silent_all']), float(r['P_silent_Z'])))
    return '\n'.join(out)


def cmp_table(rows):
    keys = sorted({(int(r['code']), r['noise'], float(r['p'])) for r in rows if 'cmp' in r['tags']})
    out = []
    for code, noise, p in keys:
        rs = [r for r in rows if int(r['code']) == code and r['noise'] == noise and float(r['p']) == p and
              'cmp' in r['tags'] and r['basis'] == 'Z']
        if not rs:
            continue
        out.append('\n[[%d]] %s, $p=%g$, %s shots (same shots for every decoder)\n' % (code, noise, p, rs[0]['shots']))
        out.append('| decoder | errors | LER per round [95% CI] | ms per shot | BP converged |')
        out.append('|---|---|---|---|---|')
        for r in sorted(rs, key=lambda r: (int(r['errors']), float(r['ms_per_shot']))):
            k = int(r['errors'])
            if k == 0:
                ler = r'$<%s$' % sci(float(r['LER_hi']))
            else:
                ler = r'$%s$ [$%s$, $%s$]' % (sci(float(r['LER_per_round'])), sci(float(r['LER_lo'])),
                                            sci(float(r['LER_hi'])))
            out.append('| `%s` | %d | %s | %.2f | %.4f |' % (r['decoder'], k, ler, float(r['ms_per_shot']),
                                                           float(r['bp_conv_frac'])))
    return '\n'.join(out)


if __name__ == '__main__':
    best = load('results.csv')
    allr = load('results_all_decoders.csv')
    print('## grid (best decoder)\n')
    print(grid_table(best))
    print('\n## decoder comparison\n')
    print(cmp_table(allr))
