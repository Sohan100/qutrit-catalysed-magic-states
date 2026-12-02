"""R11Y: failures (1 - F > 1e-6) among the processed subset rows of a check run, per kind (changed, new, flag silent/not),
pass level (production t60s, recovered C) and growth (ZM), with the scores of the failures."""
import sys, json
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/R11Y_yield/code/stack10')
from r2i_table import zm
U, G = sys.argv[1], sys.argv[2]
A = {x['pos']: x for x in json.load(open(U + '.added.json'))['added']}
t = np.load(U + '.t60s.npz'); g = np.load(G + '.r2iG.npz')
out = dict(n_sub=len(A), prod=len(t['pos']), fails=[])
def kind(p):
    a = A[int(p)]
    kd = a.get('kind', 'flag')
    return kd + ('' if kd != 'flag' else (':silent' if a.get('silent', True) else ':dev'))
cnt = {}
for i, p in enumerate(t['pos']):
    k = kind(p); cnt.setdefault(k, [0, 0, 0]); cnt[k][0] += 1
gZm, FZm = zm(g['p_F'], g['p_WpZ'], g['p_WtZ'], g['p_FZt'])
for i in np.flatnonzero((1 - t['F'] > 1e-6) | (1 - FZm > 1e-6)):
    k = kind(t['pos'][i]); cnt[k][1] += int(1 - t['F'][i] > 1e-6); cnt[k][2] += int(1 - FZm[i] > 1e-6)
    out['fails'].append(dict(kind=k, s=A[int(t['pos'][i])]['s'], pass_F=float(t['F'][i]), gX=float(t['gX'][i]), gZ=float(t['gZ'][i]),
                             grow_F=float(FZm[i]), ggX=float(g['p_gX'][i]), ggZ=float(gZm[i])))
try:
    cz = np.load(U + '.r2iC.npz')
    if 'idx_rec' in cz.files and len(cz['idx_rec']):
        gZr, FZr = zm(g['r_F'], g['r_WpZ'], g['r_WtZ'], g['r_FZt'])
        for i, p in enumerate(cz['idx_rec']):
            k = 'rec:' + kind(p); cnt.setdefault(k, [0, 0, 0]); cnt[k][0] += 1
            cnt[k][1] += int(1 - cz['F'][i] > 1e-6); cnt[k][2] += int(1 - FZr[i] > 1e-6)
            if 1 - cz['F'][i] > 1e-6 or 1 - FZr[i] > 1e-6:
                out['fails'].append(dict(kind=k, s=A[int(p)]['s'], pass_F=float(cz['F'][i]), est_cat=float(cz['est_cat'][i]), grow_F=float(FZr[i])))
except FileNotFoundError:
    pass
out['by_kind'] = {k: dict(n=v[0], pass_fail=v[1], grow_fail=v[2]) for k, v in cnt.items()}
print(json.dumps(out))
