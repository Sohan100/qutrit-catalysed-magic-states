# Census summary (agent R9D_deep): single-fault census of a deep design through the adopted arms.
#   pass: production pass decoder (dec_is, frozen transient table) on every catalyst-accepted single-fault row with an
#         outer detector or a raw F < 1 (catfilter9.py); growth: g8.py with zero growth noise on the same rows, arm
#         grow:ZM (X from the joint split decoder, Z from the per-class min of joint matching and ZT, R2M/R8G zm).
#   python3 cen9sum.py <tag> <out.json>
import sys, os, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from e2e_lowp import zm
tag, outp = sys.argv[1:3]
eng = json.load(open(tag + '.single.json'))
cnt = json.load(open(tag + '.cnt.json'))
o = np.load(tag + '.o.npz')
F = o['F']; est = o['est']; bad = 1 - F > 1e-6
res = dict(engine=dict((k, eng.get(k)) for k in ('locations', 'faults', 'faults_bad', 'faults_always_accepted')), catfilter=cnt,
           pass_prod=dict(rows=int(len(F)), fail=int(bad.sum()), lowest_failing_est=float(est[bad].min()) if bad.any() else None,
                          max_est=float(est.max()) if len(est) else None))
g = np.load(tag + '.g11.npz')
_, FZm = zm(g)
gb = 1 - FZm > 1e-6; gbp = 1 - g['F'] > 1e-6
res['grow_ZM'] = dict(rows=int(len(FZm)), fail=int(gb.sum()))
res['grow_prod'] = dict(rows=int(len(FZm)), fail=int(gbp.sum()))
res['clean_adopted'] = bool(res['pass_prod']['fail'] == 0 and res['grow_ZM']['fail'] == 0 and eng.get('faults_bad', 0) == 0)
json.dump(res, open(outp, 'w'), indent=1)
print(json.dumps(res))
