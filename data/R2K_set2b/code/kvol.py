"""Expected pass volume per attempt (qudit-rounds) of a set-2 chunk under the production rule (t54bb.py: an attempt
stops counting at its first TL2 catalyst rejection) and under the catalyst posterior (every completed shot runs to the
end of the noisy pass, since the posterior needs the full deviation pattern).
    python3 kvol.py <pir> <shots.jsonl[.gz]> <engine.json> <out.json>"""
import sys, json, os
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (os.environ.get('PROTOSIM'), '@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim', os.getcwd()):
    if _p and os.path.isdir(os.path.join(_p, 'post')):
        sys.path.insert(0, _p); break
sys.path.insert(0, HERE)
from post.softcat import CatalystSeries
from post.soft import pir_det_tags
from shots import load_rows
path, shots_file, engine_json, out = sys.argv[1:5]
meta = json.load(open(path[:-4] + '.meta.json'))
_noise = meta['noise']['name'] if isinstance(meta.get('noise'), dict) else ('SD6' if 'SD6' in path else 'SI1000')
TPR = {'SI1000': 11.0, 'SD6': 6.0}[_noise]
proto = meta['meta']['protocol'] if 'protocol' in meta['meta'] else meta['meta']
live = np.array(meta['live_counts']).reshape(len(meta['live_counts']), -1).sum(axis=1)
tick_orig = np.array(meta['tick_orig'])
det_tick = np.array(meta['det_tick'])
ideal = [ph for ph in proto.get('phases', []) if ph['name'] == 'ideal_final_round']
t_ideal_orig = ideal[0]['t0'] if ideal else int(tick_orig[-1]) + 1
c_end = int(np.searchsorted(tick_orig, t_ideal_orig))
cum = np.concatenate([[0], np.cumsum(live)])
eng = json.load(open(engine_json))
n_total = int(eng['agg']['shots'])
V_ab = 0.0; n_ab = 0
for a, cnt in eng['agg']['abort_hist'].items():
    V_ab += cnt * cum[min(int(a) + 1, c_end)]; n_ab += cnt
tags = pir_det_tags(path); ndet = max(tags) + 1
outer = json.load(open(path[:-4] + '.outer.json'))
r = load_rows(shots_file, ndet, len(outer['data_ids']))
D = r['D']; S = D.shape[0]
cs = CatalystSeries(path)
t_rej = np.full(S, c_end, dtype=np.int64)
for key, ds in cs.series.items():
    if len(ds) < 2:
        continue
    sub = D[:, ds]; c2 = np.cumsum(sub, axis=1); hit = c2 >= 2
    anyh = hit.any(axis=1); first = np.argmax(hit, axis=1)
    tt = det_tick[np.array(ds)][first]
    t_rej = np.where(anyh, np.minimum(t_rej, tt + 1), t_rej)
EVp = (V_ab + cum[np.minimum(t_rej, c_end)].sum()) / n_total
EVc = (V_ab + S * cum[c_end]) / n_total
# early rejection under the catalyst posterior (variant catE): a series whose second deviation arrives while its first
# deviation's check interval started before the last qutrit's first gate-2 CC layer is rejected at that moment (the
# v3 pre-filter rejects every persistent error of that kind; the posterior is computed only for the rest)
from post.transient import Transients
tr = Transients(path)
nlay = len(set(r_ for _, _, r_, _, _ in tr.cc))
by_t = {}
for idx, tk, r_, q, t in tr.cc:
    by_t.setdefault(t, []).append(tk)
g2 = max(sorted(v)[nlay] for v in by_t.values())
slot_ticks = {key: [i['tick'] for i in lst] for key, lst in tr.series.items()}
t_rejE = np.full(S, c_end, dtype=np.int64)
for key, ds in cs.series.items():
    if len(ds) < 2:
        continue
    sub = D[:, ds]; c2 = np.cumsum(sub, axis=1); hit = c2 >= 2
    anyh = hit.any(axis=1); second = np.argmax(hit, axis=1); first = np.argmax(sub, axis=1)
    tk = np.array(slot_ticks[key])
    prev = np.where(first > 0, tk[np.maximum(first - 1, 0)], -1)
    early = anyh & (prev < g2)
    tt = det_tick[np.array(ds)][second]
    t_rejE = np.where(early, np.minimum(t_rejE, tt + 1), t_rejE)
earlyE = t_rejE < c_end
EVe = (V_ab + cum[np.minimum(t_rejE, c_end)].sum()) / n_total
assert n_ab + S == n_total, (n_ab, S, n_total)
json.dump(dict(EV_rounds_prod=EVp / TPR, EV_rounds_cat=EVc / TPR, EV_rounds_catE=EVe / TPR, V_full_rounds=cum[c_end] / TPR,
               n_total=n_total, completed=S, aborted=n_ab, g2=int(g2)), open(out, 'w'))
np.save(out[:-5] + '.earlyE.npy', earlyE)
print('EV per attempt: production %.1f, catalyst posterior %.1f (with early rejection %.1f) qudit-rounds (full pass %.1f); '
      'early-rejected completed shots %d of %d' % (EVp / TPR, EVc / TPR, EVe / TPR, cum[c_end] / TPR, earlyE.sum(), S))
