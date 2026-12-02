# P5 + XW on selected recovered shots of a laptop chunk (agent R3P_posterior)
#   python3 fails5x.py pir chunk.jsonl.gz cand.npz k1,k2,...
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PROTO = os.path.expanduser('~/mnt/qcat/root/home/claude/work/protosim')
if not os.path.isdir(PROTO):
    PROTO = '@QCAT_ROOT@/root/home/claude/work/protosim'
sys.path.insert(0, PROTO); sys.path.insert(0, HERE)
from post.soft import pir_det_tags
from post.mirror import build_mirror
from post.liftgap import LiftGap2
from shots import load_rows
from steanepost5 import SteanePost5
t0 = time.time()
pir, shots, candf, ks = sys.argv[1:5]
ks = [int(x) for x in ks.split(',')]
tags = pir_det_tags(pir); ndet = max(tags) + 1
outer = json.load(open(pir[:-4] + '.outer.json'))
c = np.load(candf)
r = load_rows(shots, ndet, len(outer['data_ids']))
D = r['D'][c['idx_rec'][ks]]
del r
M = SteanePost5(pir)
M.set_mu({'X': c['mu_X'], 'Z': c['mu_Z']})
C = M.SL.codes(D)
out = {}
for nm, rw in (('A', 'layers'), ('B', None)):
    m = build_mirror(pir, 'X', cat_z=0.0, reject_windows=rw, lam_det=True, window=False, tref='g1', lam_soft=6.5e-6, rej_mode='mark')
    drop = [j for j, src in enumerate(m.det_src) if src[0] == 'pir' and 'FLAG' in tags[src[1]] and 'PS' not in tags[src[1]]]
    wit = [j for j, src in enumerate(m.det_src) if src[0] == 'pir' and ('WIT' in tags[src[1]] or 'CPF' in tags[src[1]])]
    lg = LiftGap2(m, drop_dets=drop, constraint_dets=wit)
    s_ = m.syndromes(D); s2 = s_.copy()
    if drop:
        s2[:, drop] = 0
    p_, g_ = lg.decode(s2); _, pw_ = lg.soft_decode(s_)
    out[nm] = (p_, pw_)
for i, k in enumerate(ks):
    info, post = M.explain5({'X': C['X'][i], 'Z': C['Z'][i]})
    same = out['A'][0][i] == out['B'][0][i]
    pwxw = max(c['pwX'][k], out['B'][1][i] if same else 1 - out['B'][1][i])
    eJ = 0.75 * c['pwX'][k] + c['pwZ'][k] + c['est_cat'][k]
    e5 = 0.75 * c['pwX'][k] + c['pwZ'][k] + info['est_cat']
    e5x = 0.75 * pwxw + c['pwZ'][k] + info['est_cat']
    print('k %5d F %.2f estJ %.1e est5 %.1e est5X %.1e | pwX %.1e pwXW %.1e pwZ %.1e catJ %.1e cat5 %.1e' % (
        k, c['F'][k], eJ, e5, e5x, c['pwX'][k], pwxw, c['pwZ'][k], c['est_cat'][k], info['est_cat']))
print('%.0fs' % (time.time() - t0))
