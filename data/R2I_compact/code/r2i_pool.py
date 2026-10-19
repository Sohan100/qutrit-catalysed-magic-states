"""Compact export and pooling of r2i_table.py results (agent R2I).
    python3 r2i_pool.py export table.json label > compact.json      (per group and arm: n_total, Ymax, per Y n/k/S,
                                                                    Y at P, qudit-rounds, restart factor)
    python3 r2i_pool.py pool out.md compact.json [...] --map 'B0a,B0c,B0p,B0g,B0d:B0' 'B1,B1p:B1'
Pooling over groups of the same circuit: at each yield Y the failure counts k, the summed infidelity S and the
accepted counts n add (each group is cut at the same Y, a stratified estimate of the pooled cut); 90% Poisson limits as
dmc_lib.  Y at P is not additive: the pooled table shows the value of the largest group.
"""
import json
import sys

import numpy as np
from scipy.stats import chi2

YS = ('0.30', '0.25', '0.20', '0.15', '0.10')
PS = ('1e-05', '3e-06')


def ul(k, cl=0.9):
    return 0.5 * chi2.ppf(cl, 2 * (k + 1))


def export(f, label, prefix=None):
    t = json.load(open(f))
    out = {}
    for design, res in t.items():
        for B, g in res.items():
            if ' vs ' in B:
                continue
            ncp = g.get('n_cprep')
            for arm, s in g['arms'].items():
                if prefix and not arm.startswith(prefix):
                    continue
                e = dict(label=label, n_total=g['n_total'], n_cprep=ncp, n_acc=s['n_acc'], k_all=s['k_all'],
                         qr=s.get('qr_at_P1e-5'), qrr=s.get('qr_at_P1e-5_restart'), qr_all=s.get('qr_all'))
                for y in YS:
                    r = s['Y' + y]
                    e['Y' + y] = None if r is None else [r['n_acc'], r['k'], r['S']]
                for p in PS:
                    r = s['P' + p]
                    e['P' + p] = None if r is None else [r['A'], r['k'], r['n_acc']]
                out.setdefault(design, {}).setdefault(B, {})[arm] = e
            if design in out:
                out[design].setdefault(B + '#paired', {k: v for k, v in g.get('paired', {}).items()
                                                       if not prefix or k.startswith(prefix)})
    json.dump(out, sys.stdout)


def fmt(n, k, S):
    if k == 0:
        return '<%.1e (0)' % (ul(0) / n)
    mean_bad = S / k
    return '%.1e (%d)' % (S / n, k)


def pool(outf, files, maps):
    gmap = {}
    for m in maps:
        src, dst = m.split(':')
        for s in src.split(','):
            gmap[s] = dst
    data = [json.load(open(f)) for f in files]
    L = []
    for design in ('dev17l', 'dev22q'):
        pooled = {}
        for d in data:
            for B, arms in d.get(design, {}).items():
                if B.endswith('#paired'):
                    continue
                P = gmap.get(B, B)
                for arm, e in arms.items():
                    q = pooled.setdefault((P, arm), dict(n_total=0, n_acc=0, k_all=0, groups=[], Y={}, best=None,
                                                         ncp=0, V=0.0, Vr=0.0, nqr=0))
                    q['n_total'] += e['n_total']
                    q['n_acc'] += e['n_acc']
                    q['k_all'] += e['k_all']
                    q['groups'].append('%s:%s(%.1fM)' % (e['label'], B, e['n_total'] / 1e6))
                    if e.get('n_cprep'):
                        q['ncp'] += e['n_cprep']
                    for y in YS:
                        if e['Y' + y] is None:
                            q['Y'].setdefault(y, None)
                            q['Y'][y] = 'na'
                            continue
                        if q['Y'].get(y) == 'na':
                            continue
                        a = q['Y'].setdefault(y, [0, 0, 0.0])
                        if a is None:
                            a = q['Y'][y] = [0, 0, 0.0]
                        a[0] += e['Y' + y][0]
                        a[1] += e['Y' + y][1]
                        a[2] += e['Y' + y][2]
                    if q['best'] is None or e['n_total'] > q['best']['n_total']:
                        q['best'] = e
                    if e.get('qr') and e.get('P1e-05'):
                        n5 = e['P1e-05'][2]
                        q['V'] += e['qr'] * n5
                        q['Vr'] += e['qrr'] * n5
                        q['nqr'] += n5
        L.append('\n### %s (pooled over groups of the same circuit)\n' % design)
        L.append('| B | arm | attempts | Ymax | ' + ' | '.join('P@Y=%s' % y for y in YS) +
                 ' | Y@P=1e-5 | Y@P=3e-6 | qr/state (restart) | groups |')
        L.append('|' + '---|' * 12)
        for (P, arm), q in sorted(pooled.items()):
            cells = []
            for y in YS:
                a = q['Y'].get(y)
                cells.append('-' if a in (None, 'na') else fmt(a[0], a[1], a[2]))
            b = q['best']
            yp = []
            for p in PS:
                r = b['P' + p]
                yp.append('-' if r is None else '%.3f (%d)' % (r[0], r[1]))
            qr = ('%.0f (%.0f)' % (q['V'] / q['nqr'], q['Vr'] / q['nqr'])) if q['nqr'] else '-'
            L.append('| %s | %s | %.1fM | %.3f | %s | %s | %s | %s |' % (
                P, arm, q['n_total'] / 1e6, q['n_acc'] / q['n_total'], ' | '.join(cells), ' | '.join(yp), qr,
                ', '.join(q['groups'])))
        # paired tests summed over groups (gains and losses add; sign test on the sums)
        from scipy.stats import binom
        tests = {}
        for d in data:
            for B, pr in d.get(design, {}).items():
                if not B.endswith('#paired'):
                    continue
                P = gmap.get(B[:-7], B[:-7])
                for name, cols in pr.items():
                    for y in YS:
                        c = cols.get('Y' + y)
                        if c is None:
                            continue
                        t = tests.setdefault((P, name), {}).setdefault(y, [0, 0, 0, 0])
                        t[0] += c['k0']
                        t[1] += c['k1']
                        t[2] += c['gained']
                        t[3] += c['lost']
        L.append('\nPaired tests, summed over groups (k before -> after, +gained -lost, two-sided sign test):\n')
        for (P, name), cols in sorted(tests.items()):
            cells = []
            for y in YS:
                if y not in cols:
                    cells.append('Y%s -' % y)
                    continue
                k0, k1, g, l = cols[y]
                n = g + l
                p = 1.0 if n == 0 else min(1.0, 2 * binom.cdf(min(g, l), n, 0.5))
                cells.append('Y%s %d->%d (+%d -%d, p=%.2g)' % (y, k0, k1, g, l, p))
            L.append('- %s %s: %s' % (P, name, ' | '.join(cells)))
    open(outf, 'w').write('\n'.join(L) + '\n')
    print('\n'.join(L))


if __name__ == '__main__':
    if sys.argv[1] == 'export':
        export(sys.argv[2], sys.argv[3], sys.argv[4] if len(sys.argv) > 4 else None)
    else:
        i = sys.argv.index('--map')
        pool(sys.argv[2], sys.argv[3:i], sys.argv[i + 1:])
