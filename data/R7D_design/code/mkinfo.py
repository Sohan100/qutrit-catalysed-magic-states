"""Turn a cat_prep_soft build into the info-only preparation variant: the CPREP detectors lose PS and SOFT and their tag
CPREP becomes CPI, so they are recorded but neither post-selected nor part of the TL2 series.
    python mkinfo.py <src stem> <dst stem>   (stems without extension, in the current directory)"""
import json, shutil, sys
src, dst = sys.argv[1], sys.argv[2]
for ext in ('.catalyst.json', '.outer.json'):
    shutil.copy(src + ext, dst + ext)
n = 0
out = []
for l in open(src + '.pir').read().split('\n'):
    if l.startswith('DET ') and 'CPREP' in l.split()[2]:
        f = l.split(' ')
        f[2] = ','.join('CPI' if t == 'CPREP' else t for t in f[2].split(',') if t not in ('SOFT', 'PS'))
        l = ' '.join(f)
        n += 1
    out.append(l.replace(src, dst))
open(dst + '.pir', 'w').write('\n'.join(out))
m = json.load(open(src + '.meta.json'))
for i, t in enumerate(m['det_tags']):
    if 'CPREP' in t:
        m['det_tags'][i] = ['CPI' if x == 'CPREP' else x for x in t if x not in ('SOFT', 'PS')]
json.dump(m, open(dst + '.meta.json', 'w'))
pr = json.load(open(src + '.protocol.json'))
pr['knobs']['r7d_prep'] = 'info: catalyst preparation detectors recorded, not post-selected, not in the TL2 series'
json.dump(pr, open(dst + '.protocol.json', 'w'), indent=1)
print(dst, 'renamed', n)
