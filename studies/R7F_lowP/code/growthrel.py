# Relation between the pass estimate and the growth key on campaign production shots of the deep designs (agent R7F_lowP).
# For each production-accepted shot: pass key -10 log10(est), growth key min(gX, gZM) in dB (ZM as points.py). We report
# how far the growth key can sit above the pass key, for all shots and for failing shots.
#   python3 growthrel.py <campaign dir> <out.json>
import sys, os, glob, json
import numpy as np
sys.path.insert(0, os.path.expanduser('~/mnt/qcat/studies/R4V_verify/stack'))
import points
d, outp = sys.argv[1], sys.argv[2]
P, G, B = [], [], []
nmis = 0
for e in sorted(glob.glob(d + '/*.engine.json')):
    st = e[:-12]
    qs = sorted(glob.glob(st + '.jsonl.q*.npz'))
    if not qs or not os.path.exists(st + '.g3m.npz'):
        continue
    z = np.load(qs[0]); gz = np.load(st + '.g3m.npz')
    if len(gz['F']) != len(z['F']):
        nmis += 1; continue
    ep = 0.75 * z['pwX'] + z['pwZ']
    gZm, FZm = points._zm(gz['WpZ'], gz['WtZ'], gz['F'], gz['FZt'])
    gm = np.minimum(gz['gX'], gZm)
    P.append(-10 * np.log10(np.maximum(ep, 1e-300))); G.append(gm); B.append(1 - FZm)
P = np.concatenate(P); G = np.concatenate(G); B = np.concatenate(B)
D = G - P
fin = np.isfinite(D) & (P < 290) & (G < 900)
res = dict(n=int(len(P)), n_fin=int(fin.sum()), mismatched_chunks=nmis)
q = [0.5, 0.9, 0.99, 0.999, 0.9999, 0.99999, 1.0]
res['D_quantiles'] = {str(x): float(np.quantile(D[fin], x)) for x in q}
for th in (50, 60, 70, 80):
    m = fin & (P < th)
    res['pass_below_%d' % th] = dict(n=int(m.sum()), D_max=float(D[m].max()) if m.any() else None,
                                     frac_growth_ge=float((G[m] >= th).mean()) if m.any() else None,
                                     n_growth_ge_th=int((G[m] >= th).sum()), n_growth_ge_th_plus10=int((G[m] >= th + 10).sum()))
bad = fin & (B > 1e-6)
res['fails'] = dict(n=int(bad.sum()), D_max=float(D[bad].max()) if bad.any() else None,
                    top=sorted([(float(P[i]), float(G[i])) for i in np.flatnonzero(bad)], key=lambda x: -x[1])[:10])
json.dump(res, open(outp, 'w'), indent=1)
print(json.dumps(res, indent=1)[:2500])
