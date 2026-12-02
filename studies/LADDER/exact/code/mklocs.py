"""catalyst-side locations of a PIR (qutrit and hybrid noise, and qubit noise on copies), for strat locs="""
import json, sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pirmap import PirMap
pir, out = sys.argv[1], sys.argv[2]
M = PirMap(pir)
proto = json.load(open(pir[:-4] + '.protocol.json'))
copies = set()
for line in open(pir):
    f = line.split()
    if f and f[0] == 'CC':
        for i in range(1, len(f), 3):
            copies.add(int(f[i + 1]))
L = [l['loc'] for l in M.locs if l['rate'] > 0 and (l['kind'] in 'th' or any(q in copies for q in l['q']))]
open(out, 'w').write('\n'.join(map(str, L)) + '\n')
print(len(L), 'locations')
