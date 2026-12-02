"""Compact table of ana.json: one line per point, p and cut u.

    python3 table.py <ana.json> [noise] [u,u,...]

Columns: N attempts, Y_max, then per cut: kept fraction Y, failures k split as F=1/4 (q), F=0 (z), F=1/2 (h), and P.
"""
import json, sys

a = json.load(open(sys.argv[1]))
noise = sys.argv[2] if len(sys.argv) > 2 else None
us = [float(x) for x in sys.argv[3].split(',')] if len(sys.argv) > 3 else [1, 1.5, 2, 2.5]
UNITS = (0.5, 1, 1.5, 2, 2.5, 3, 4, 5)
rows = sorted(a.values(), key=lambda r: (r['noise'], r['name'], r['p']))
for r in rows:
    if noise and r['noise'] != noise:
        continue
    s = '%-9s %-6s %-7g N %5.1fM Ymax %.4f |' % (r['name'], r['noise'], r['p'], r['N'] / 1e6, r['db'][0]['Y'])
    for u in us:
        c = r['units'][UNITS.index(u)]
        P = ('%.1e' % c['P']) if c['k'] else ('<%.0e' % c['P90'] if c.get('P90') else '-')
        s += ' u%g Y%.3f k%d(q%d z%d h%d) %s |' % (u, c['Y'], c['k'], c.get('kq', 0), c.get('k0', 0), c.get('kh', 0), P)
    print(s)
