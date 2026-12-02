"""R11Y: information-only catalyst preparation on an existing PIR (as build10's cat_prep_info): the CPREP detectors
lose PS and CPREP becomes CPI (recorded, not post-selected, not in the TL2 series).  Edits <pir> and its meta in place.
    python3 retagPI.py <pir>"""
import sys, json
p = sys.argv[1]
L = open(p).read().split('\n'); n = 0
for i, l in enumerate(L):
    if l.startswith('DET ') and 'CPREP' in l.split()[2]:
        f = l.split(' ')
        tg = [t for t in f[2].split(',') if t not in ('PS', 'CPREP')] + ['CPI']
        f[2] = ','.join(tg); L[i] = ' '.join(f); n += 1
open(p, 'w').write('\n'.join(L))
m = json.load(open(p[:-4] + '.meta.json'))
m['det_tags'] = [([t for t in g if t not in ('PS', 'CPREP')] + ['CPI']) if 'CPREP' in g else g for g in m['det_tags']]
json.dump(m, open(p[:-4] + '.meta.json', 'w'))
print('retagged', n)
