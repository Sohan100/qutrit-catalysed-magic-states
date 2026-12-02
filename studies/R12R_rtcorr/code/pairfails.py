"""R12R: failures (1 - F > 1e-6) of a pair-test chunk at pass level (production + C) and after growth without growth
noise, with their scores; RC rows marked.   python3 pairfails.py <tag> <growth stem>"""
import sys, glob, json, os
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/R11Y_yield/code/stack10')
from r2i_table import zm
T, G = sys.argv[1], sys.argv[2]
z = np.load(glob.glob(T + '.jsonl.q*.npz')[0]); cz = np.load(T + '.r2iC.npz')
r = np.load(T + '.rcest.npz') if os.path.exists(T + '.rcest.npz') else None
est = r['est'] if r is not None else np.zeros(len(z['F'])); act = r['act'] if r is not None else np.zeros(len(z['F']), bool)
out = dict(prod=int(len(z['F'])), rc=int(act.sum()), rec=int(len(cz['F'])) if 'F' in cz.files else 0, fails=[])
key = 0.75 * z['pwX'] + z['pwZ'] + est
gp = None
if os.path.exists(G + '.r2iG.npz'):
    g = np.load(G + '.r2iG.npz')
    if 'p_F' in g.files:
        gZm, FZm = zm(g['p_F'], g['p_WpZ'], g['p_WtZ'], g['p_FZt'])
        gc = np.where(est > 0, -10 * np.log10(np.maximum(est, 1e-300)), 999.0)
        gp = (np.minimum(np.minimum(g['p_gX'], gZm), gc), 1 - FZm)
for i in np.flatnonzero((1 - z['F'] > 1e-6) | ((gp[1] > 1e-6) if gp is not None else False)):
    out['fails'].append(dict(row=int(i), rc=bool(act[i]), pass_bad=float(1 - z['F'][i]), pass_db=float(-10 * np.log10(max(key[i], 1e-300))),
                             grow_bad=float(gp[1][i]) if gp is not None else None, grow_db=float(gp[0][i]) if gp is not None else None))
if 'F' in cz.files and len(cz['F']):
    for i in np.flatnonzero(1 - cz['F'] > 1e-6):
        out['fails'].append(dict(row=int(cz['idx_rec'][i]), kind='C', pass_bad=float(1 - cz['F'][i]),
                                 pass_db=float(-10 * np.log10(max(0.75 * cz['pwX'][i] + cz['pwZ'][i] + cz['est_cat'][i], 1e-300)))))
out['fails'].sort(key=lambda f: -max(f['pass_db'], f.get('grow_db') or 0))
out['n_fail'] = len(out['fails'])
out['top'] = [(round(f['pass_db'], 1), round(f['grow_db'], 1) if f.get('grow_db') is not None else None, f.get('rc')) for f in out['fails'][:8]]
print(json.dumps(dict(prod=out['prod'], rc=out['rc'], rec=out['rec'], n_fail=out['n_fail'], top=out['top'])))
json.dump(out, open(T + '.fails.json', 'w'))
