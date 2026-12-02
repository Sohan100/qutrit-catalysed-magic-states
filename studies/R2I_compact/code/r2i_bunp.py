# unpaired B1 vs B0 tests on pooled counts (agent R2I): conditional binomial test of k1 given k0 + k1 and the accepted
# counts.   python3 r2i_bunp.py compact.json [...] --map ...   (same grouping as r2i_pool.py)
import json, sys
from scipy.stats import binom
YS = ('0.30', '0.25', '0.20', '0.15', '0.10')
i = sys.argv.index('--map')
files, maps = sys.argv[1:i], sys.argv[i + 1:]
gmap = {}
for m in maps:
    src, dst = m.split(':')
    for s in src.split(','):
        gmap[s] = dst
pooled = {}
for f in files:
    d = json.load(open(f))
    for design, groups in d.items():
        for B, arms in groups.items():
            if B.endswith('#paired'):
                continue
            P = gmap.get(B, B)
            for arm, e in arms.items():
                for y in YS:
                    v = e['Y' + y]
                    key = (design, P, arm, y)
                    if v is None:
                        pooled[key] = None
                        continue
                    if key in pooled and pooled[key] is None:
                        continue
                    a = pooled.setdefault(key, [0, 0])
                    a[0] += v[0]
                    a[1] += v[1]
for design in ('dev17l', 'dev22q'):
    arms = sorted({k[2] for k in pooled if k[0] == design})
    for arm in arms:
        cells = []
        for y in YS:
            a, b = pooled.get((design, 'B0', arm, y)), pooled.get((design, 'B1', arm, y))
            if not a or not b:
                cells.append('Y%s -' % y)
                continue
            n0, k0 = a
            n1, k1 = b
            n = k0 + k1
            pe = n1 / (n0 + n1)
            p = 1.0 if n == 0 else min(1.0, 2 * min(binom.cdf(k1, n, pe), binom.sf(k1 - 1, n, pe)))
            cells.append('Y%s B0 %d/%.2gM B1 %d/%.2gM p=%.2g' % (y, k0, n0 / 1e6, k1, n1 / 1e6, p))
        print('%s %-8s %s' % (design, arm, ' | '.join(cells)))
