"""R10A2 copy of R7D census_check.py: single-fault census check, growth outputs in a variant dir.
    python census_check10.py <tag> <growth out stem> <noise>"""
import sys, os, json, glob
import numpy as np
for p in ('@QCAT_ROOT@/studies/R10A_si1000g/code/stack10', '@QCAT_ROOT@/studies/R10A_si1000g/code/stack10'):
    if os.path.isdir(p):
        sys.path.insert(0, p)
import r2i_table as T
tag, outp, noise = sys.argv[1], sys.argv[2], sys.argv[3]
r = T.load_chunk({'tag': tag, 'out': outp}, noise)
out = {'tag': tag, 'rows': int(r['n_total'])}
def cnt(name, bad):
    bad = np.asarray(bad, float)
    out[name] = dict(n=int(len(bad)), fail=int((bad > 1e-6).sum()))
cnt('pass_prod', r['pass_prod']['bad'])
if 'pass_rec' in r:
    cnt('pass_C', r['pass_rec']['bad'])
if 'pass_D' in r:
    cnt('pass_D', r['pass_D']['bad'])
if 'grow_prod' in r:
    cnt('grow_prod_base', r['grow_prod']['bad0'])
    cnt('grow_prod_ZM', r['grow_prod']['bad1'])
if 'grow_rec' in r:
    cnt('grow_rec_base', r['grow_rec']['bad0'])
    cnt('grow_rec_ZM', r['grow_rec']['bad1'])
eng = json.load(open(tag + '.engine.json'))['agg']
out['status'] = eng.get('single_status')
out['clean_adopted'] = all(out[k]['fail'] == 0 for k in ('pass_prod', 'pass_C', 'grow_prod_ZM', 'grow_rec_ZM') if k in out) and \
    ('pass_D' not in out or out['pass_D']['fail'] == 0)
print(json.dumps(out))
