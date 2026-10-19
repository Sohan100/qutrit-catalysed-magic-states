# expected pass volume per attempt (qudit-ticks and qudit-rounds, 1 round = 11 compiled SI1000 ticks): aborted shots
# stop at their abort tick, TL2 rejections at the second deviation of a catalyst series, the rest at the start of the
# ideal final round
import sys, json, numpy as np
sys.path.insert(0, '.')
from post.soft import SoftAnalyzer
# one round = the compiled duration of one round of the d=15 escape code under the same noise model
TPR = None
path, shots_file, engine_json, n_total = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
meta = json.load(open(path[:-4] + '.meta.json'))
_noise = meta['noise']['name'] if isinstance(meta.get('noise'), dict) else 'SI1000'
TPR = {'SI1000': 11.0, 'SD6': 6.0}[_noise]
proto = meta['meta']['protocol'] if 'protocol' in meta['meta'] else meta['meta']
live = np.array(meta['live_counts']).reshape(len(meta['live_counts']), -1).sum(axis=1)
tick_orig = np.array(meta['tick_orig'])
det_tick = np.array(meta['det_tick'])
phases = proto.get('phases', [])
ideal = [ph for ph in phases if ph['name'] == 'ideal_final_round']
t_ideal_orig = ideal[0]['t0'] if ideal else int(tick_orig[-1]) + 1
c_end = int(np.searchsorted(tick_orig, t_ideal_orig))      # first compiled tick of the ideal round
cum = np.concatenate([[0], np.cumsum(live)])
V_full = cum[c_end]
eng = json.loads(open(engine_json).read().split('\n')[0] if False else open(engine_json).read())
ab = eng['agg']['abort_hist']
V_ab = 0.0; n_ab = 0
for a, cnt in ab.items():
    a = int(a)
    c = min(a + 1, c_end)          # abort_hist keys are compiled ticks (independent review)
    V_ab += cnt * cum[c]
    n_ab += cnt
A = SoftAnalyzer(path, policy='tl2s', rejw='layers', xdec='match', tref='g1', lam_soft=1e-6)
sh = A.load(shots_file)
D = sh['D']
S = D.shape[0]
t_rej = np.full(S, c_end, dtype=np.int64)
for key, ds in A.cser.series.items():
    if len(ds) < 2: continue
    sub = D[:, ds]
    cs = np.cumsum(sub, axis=1)
    hit = cs >= 2
    anyh = hit.any(axis=1)
    first = np.argmax(hit, axis=1)
    tt = det_tick[np.array(ds)][first]
    t_rej = np.where(anyh, np.minimum(t_rej, tt + 1), t_rej)
V_na = cum[np.minimum(t_rej, c_end)].sum()
assert n_ab + S == n_total, (n_ab, S, n_total)
EV = (V_ab + V_na) / n_total
print('pass: qudits peak %d, full noisy volume %.0f qudit-ticks (%.0f qudit-rounds), %d compiled ticks' % (live.max(), V_full, V_full / TPR, c_end))
print('expected volume per attempt %.0f qudit-ticks = %.0f qudit-rounds (aborted %.3f of shots)' % (EV, EV / TPR, n_ab / n_total))
json.dump(dict(EV_ticks=EV, EV_rounds=EV / TPR, V_full_rounds=V_full / TPR, peak=int(live.max()), c_end=c_end), open(shots_file + '.vol.json', 'w'))
