"""R12R: failures of production rows in an RC chunk (pass level, t60t npz): RC activity, explanation, RC log.
    python3 diag_rc.py <pir> <tag> [min gap dB]"""
import sys, glob, json, collections
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/R12R_rtcorr/code')
import rcpatch  # noqa
from rcmodel import RCModel
from post.soft import SoftAnalyzer
pir, tag = sys.argv[1], sys.argv[2]
gmin = float(sys.argv[3]) if len(sys.argv) > 3 else 20.0
rc = RCModel(pir)
z = np.load(sorted(glob.glob(tag + '.jsonl.q*.npz'))[0])
rows = [json.loads(l) for l in open(tag + '.jsonl')]
keep = [d for d in rows if d.get('st') in ('accepted', 'completed') and 'fin' in d]
A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=1.4e-5, rej_mode='mark')
sh = A.load(tag + '.jsonl')
idx = np.flatnonzero(sh['ok'])
assert len(idx) == len(z['F'])
act = rc.activity(sh['D'][idx])
g = np.minimum(z['gX'], z['gZ'])
bad = 1 - z['F'] > 1e-6
print('ok rows %d, RC rows %d (%.4f of attempts); failures %d (RC %d); above %.0f dB: %d (RC %d)' % (
    len(idx), act.sum(), act.sum() / 200000, bad.sum(), (bad & act).sum(), gmin, (bad & (g > gmin)).sum(),
    (bad & (g > gmin) & act).sum()))
kinds = collections.Counter()
for j in np.flatnonzero(act):
    H = rc.explain(sh['D'][idx[j]])
    best = max(H, key=lambda h: h[0]) if H else (0, [])
    kinds['+'.join(sorted(rc.events[e]['kind'] for e in best[1])) or 'none'] += 1
print('RC rows by best explanation', dict(kinds))
for j in np.flatnonzero(bad & (g > gmin)):
    i = idx[j]; d = keep[i]
    H = rc.explain(sh['D'][i])
    ex = [(round(w / max(sum(h[0] for h in H), 1e-300), 3), [(rc.events[e]['kind'], rc.events[e]['t'], rc.events[e]['s']) for e in ev]) for w, ev in sorted(H, key=lambda h: -h[0])[:3]]
    print('s %d F %.3f gX %.1f gZ %.1f act %d obs %s rt %s expl %s' % (
        d['s'], z['F'][j], z['gX'][j], z['gZ'][j], act[j], sorted((k[1], s) for k, s in rc.obs(sh['D'][i])),
        [e for e in d.get('rt', []) if e[0] >= 950], ex))
