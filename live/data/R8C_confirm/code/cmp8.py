"""Unpaired conditional binomial test at fixed yield between a baseline and a candidate (R7D compare7 rule):
k_cand | k_base + k_cand ~ Bin(k_tot, n_cand / (n_base + n_cand)).  Inputs are {Y: [n, k]} tables per arm and kind,
from merge8 --json (p_at_y) or from an R7D rst/pool file (points).
    python cmp8.py <base.json[:tag]> <cand.json[:tag]> [arm] [kind]     (arm default grow:ZM+C, kind plain or restart)"""
import sys, json
from scipy.stats import binomtest
arm = sys.argv[3] if len(sys.argv) > 3 else 'grow:ZM+C'
kind = sys.argv[4] if len(sys.argv) > 4 else 'restart'
def table(f):
    tag = None
    if ':' in f:
        f, tag = f.split(':', 1)
    d = json.load(open(f))
    if tag:
        d = d[tag]
    a = d['arms'][arm]
    a = a.get(kind, a)
    if 'p_at_y' in a:
        return {round(float(Y), 3): (e['n'], e['k']) for Y, e in a['p_at_y'].items()}, a['n_total']
    return {round(e['Y'], 3): (e['n'], e['k']) for e in a['points'] if 'at' not in e}, a['n_total']
tb, nb = table(sys.argv[1]); tc, nc = table(sys.argv[2])
print("%s %s: base N %s, cand N %s" % (arm, kind, nb, nc))
for Y in sorted(set(tb) & set(tc), reverse=True):
    (n1, k1), (n2, k2) = tb[Y], tc[Y]
    kt = k1 + k2
    pv = binomtest(k2, kt, n2 / (n1 + n2)).pvalue if kt else 1.0
    pl = binomtest(k2, kt, n2 / (n1 + n2), alternative='less').pvalue if kt else 1.0
    print('  Y %.3f  base %d/%d (P %.2g)  cand %d/%d (P %.2g)  p two-sided %.2g, cand lower %.2g' % (
        Y, k1, n1, k1 / n1, k2, n2, k2 / n2, pv, pl))
