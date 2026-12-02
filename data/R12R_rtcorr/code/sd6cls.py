"""R12R2: classify the failures of an SD6 check run (code/sd6chk.sh) by preparation rule (PCL, PIG, PI), RC activity
and SF0, with scores.  python3 sd6cls.py <pir> <tag> <check dir>"""
import sys, json, os, glob
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.soft import pir_det_tags
pir, T, C = sys.argv[1:4]
tags = pir_det_tags(pir)
cpi = set(j for j, t in tags.items() if 'CPI' in t)
cpiZ = set(j for j in cpi if 'ZS' in tags[j]); PCX = set(sorted(cpi)[:4]); PCC = cpi - PCX
catall = set(j for j, t in tags.items() if 'CAT' in t) - cpi
def rules(dets):
    f = set(dets) & cpi
    if not f:
        return dict(PCL=True, PIG=True, PIG0=True, PI=True, prep='')
    return dict(PCL=(f <= PCX) and not (f & PCC), PIG=not (f & cpiZ), PI=True,
                PIG0=(not (f & cpiZ)) or ((f <= cpiZ) and not (set(dets) & catall)),
                prep=('Z' if f & cpiZ else '') + ('X1' if f & PCX else '') + ('X2' if f & (PCC - cpiZ) else ''))
rows = [l for l in open(T + '.jsonl').read().split('\n') if l and '"st": "aborted"' not in l and '"st":"aborted"' not in l]
cz = np.load(T + '.r2iC.npz'); idx_ok = cz['idx_ok']
F = json.load(open(T + '.fails.json'))
out = dict(prod=F['prod'], rc=F['rc'], rec=F['rec'], fails=[])
# production rows by preparation pattern
pat = {}
for p in idx_ok:
    d = json.loads(rows[p]); r = rules(d.get('det', []))
    pat[r['prep'] or 'none'] = pat.get(r['prep'] or 'none', 0) + 1
out['prod_patterns'] = pat
for f in F['fails']:
    pos = int(f['row']) if f.get('kind') == 'C' else int(idx_ok[f['row']])
    d = json.loads(rows[pos]); r = rules(d.get('det', []))
    out['fails'].append(dict(kind=f.get('kind', 'prod'), rc=f.get('rc'), pass_db=round(f['pass_db'], 1),
                             grow_db=(round(f['grow_db'], 1) if f.get('grow_db') is not None else None),
                             bad=max(f['pass_bad'], f.get('grow_bad') or 0), prep=r['prep'], PCL=r['PCL'], PIG=r['PIG'], PIG0=r['PIG0'], PI=True,
                             fl=d.get('fl'), dets=d.get('det')[:12]))
def top(rule, th):
    return [x for x in out['fails'] if x[rule] and max(x['pass_db'], x['grow_db'] or 0) >= th]
out['n_fail_ge20'] = {r: len(top(r, 20)) for r in ('PCL', 'PIG', 'PIG0', 'PI')}
out['n_fail_ge30'] = {r: len(top(r, 30)) for r in ('PCL', 'PIG', 'PIG0', 'PI')}
sf = os.path.join(C, 'sf0check.json')
if os.path.exists(sf):
    s = json.load(open(sf))
    out['sf0'] = dict(by_kind=s.get('by_kind'), fails=[dict(kind=x['kind'], gX=round(x.get('ggX', x.get('gX', 0)), 1),
                      gZ=round(x.get('ggZ', x.get('gZ', 0)), 1), F=x.get('grow_F')) for x in s['fails']])
print(json.dumps(out, indent=None)[:3000])
json.dump(out, open(os.path.join(C, 'summary.json'), 'w'))
