"""R12R: est_cat of the production rows of an RC chunk (0 for rows without RC activity), aligned with the t60t npz.
    python3 rcest.py <pir> <tag>  -> <tag>.rcest.npz (est, act, kind code of the best explanation)"""
import sys, glob
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/R12R_rtcorr/code')
import rcpatch  # noqa
from rcpatch import model
from post.soft import SoftAnalyzer
pir, tag = sys.argv[1], sys.argv[2]
rc = model(pir)
A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=1.4e-5, rej_mode='mark')
sh = A.load(tag + '.jsonl')
idx = np.flatnonzero(sh['ok'])
z = np.load(sorted(glob.glob(tag + '.jsonl.q*.npz'))[0])
assert len(z['F']) == len(idx)
est = np.zeros(len(idx)); act = np.zeros(len(idx), bool); kind = np.zeros(len(idx), np.int8)
KC = {'D': 1, 'M': 2, 'Dm': 3, 'Dw': 4, 'I': 0}
if rc.active:
    act = rc.activity(sh['D'][idx])
    for j in np.flatnonzero(act):
        ok, e, H = rc.assess(sh['D'][idx[j]])
        assert ok
        est[j] = e
        best = max(H, key=lambda h: h[0])[1]
        kind[j] = max([KC.get(rc.events[x]['kind'], 9) for x in best] or [0])
np.savez(tag + '.rcest.npz', est=est, act=act, kind=kind)
print('rows %d RC rows %d est>1e-6 %d est>1e-5 %d' % (len(idx), act.sum(), (est > 1e-6).sum(), (est > 1e-5).sum()))
