# Qudit-rounds per attempt for set 3a (agent R2J_steane), as /tmp/claude-0/decstudy/E_protocol/code/vol.py: live
# qudits per compiled tick from the meta, an attempt stops at its engine abort tick, completed attempts run to the
# ideal final round (the qudit rule and the posterior both decide after the pass).  A3 restart: the volume up to and
# including the catalyst preparation round is spent again per restart (upper bound: outer code included).
#   python3 vol3.py pir engine.json [engine.json ...]
import sys, json
import numpy as np
pir = sys.argv[1]
meta = json.load(open(pir[:-4] + '.meta.json'))
TPR = {'SI1000': 11.0, 'SD6': 6.0}[meta['noise']['name']]
proto = meta['meta']['protocol']
lc = np.array(meta['live_counts'])
live = lc.sum(axis=1)
tick_orig = np.array(meta['tick_orig'])
ideal = [ph for ph in proto.get('phases', []) if ph['name'] == 'ideal_final_round']
c_end = int(np.searchsorted(tick_orig, ideal[0]['t0']))
cum = np.concatenate([[0], np.cumsum(live)])
tags = meta['det_tags']; det_tick = meta['det_tick']
prep_tick = max(det_tick[i] for i, g in enumerate(tags) if 'CPREP' in g)
V_ab = 0.0; n_ab = 0; nt = 0
for ej in sys.argv[2:]:
    a = json.load(open(ej))['agg']
    nt += a['shots']
    for t, c in a['abort_hist'].items():
        V_ab += c * cum[min(int(t) + 1, c_end)]; n_ab += c
V = (V_ab + (nt - n_ab) * cum[c_end]) / nt / TPR
V_restart = cum[prep_tick + 1] / TPR
print(json.dumps(dict(V_attempt=V, V_full=cum[c_end] / TPR, V_restart=V_restart, n_total=nt, frac_aborted=n_ab / nt, prep_tick=int(prep_tick), tpr=TPR)))
