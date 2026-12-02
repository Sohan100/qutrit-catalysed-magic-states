"""Expected volume per attempt of the strict set-1 pass (agent G12), in the convention of s2/t54bb.py and
s2/make_volf.py: the live qudits of every compiled tick up to the attempt's first rejecting event (the engine's abort
tick, or the earliest fired detector of a completed shot from set1_filter.py), the ideal final round left out, plus
the offline factories (engine offline_attempts per shot times the qudit-ticks of one block).  A round is 11 compiled
ticks under SI1000 and 6 under SD6.
    python3 passvol.py <pir> <engine.json> <first_tick.json or -> <out.json>
With '-' instead of the tally, completed shots count the whole pass (an upper bound)."""
import json, re, sys
import numpy as np

pir, engf, ftf, out = sys.argv[1:5]
meta = json.load(open(pir[:-4] + '.meta.json'))
noise = meta['noise']['name']
TPR = {'SI1000': 11.0, 'SD6': 6.0}[noise]
proto = meta['meta']['protocol'] if 'protocol' in meta['meta'] else meta['meta']
live = np.array(meta['live_counts']).reshape(len(meta['live_counts']), -1).sum(axis=1)
tick_orig = np.array(meta['tick_orig'])
ideal = [ph for ph in proto.get('phases', []) if ph['name'] == 'ideal_final_round']
t_ideal = ideal[0]['t0'] if ideal else int(tick_orig[-1]) + 1
c_end = int(np.searchsorted(tick_orig, t_ideal))
cum = np.concatenate([[0], np.cumsum(live)])
eng = json.load(open(engf))['agg']
shots = eng['shots']; cnt = eng['counts']
V_ab = sum(n * cum[min(int(a) + 1, c_end)] for a, n in eng['abort_hist'].items())
n_ab = sum(eng['abort_hist'].values())
if ftf != '-':
    ft = json.load(open(ftf))
    assert ft['n_accepted'] == cnt['accepted'] and ft['n_completed'] == cnt['completed'], (ft, cnt)
    V_comp = sum(n * cum[c_end if int(t) < 0 else min(int(t) + 1, c_end)] for t, n in ft['first_tick'].items())
else:
    V_comp = cnt['completed'] * cum[c_end]
V_acc = cnt['accepted'] * cum[c_end]
assert n_ab + cnt['completed'] + cnt['accepted'] == shots, (n_ab, cnt, shots)
EV_pass = (V_ab + V_comp + V_acc) / shots / TPR
# offline factories
blocks = []; cur = None
for l in open(pir).read().split('\n'):
    if l.startswith('OFFLINE_BEGIN'):
        cur = dict(ticks=0, qudits=set())
    elif l.startswith('OFFLINE_END'):
        blocks.append(cur); cur = None
    elif cur is not None:
        if l.startswith('TICK'):
            cur['ticks'] += 1
        elif l and not l.startswith('#'):
            f = l.split()
            args = f[1:]
            if f[0].startswith('TDEP') or f[0].startswith('DEP') or 'ERR' in f[0]:
                args = args[1:]
            for a in args:
                if re.fullmatch(r'\d+', a):
                    cur['qudits'].add(int(a))
att = eng.get('offline_attempts', 0) / shots
per_attempt = (sum(len(b['qudits']) * b['ticks'] for b in blocks) / len(blocks) / TPR) if blocks else 0.0
V_fac = att * per_attempt
res = dict(EV_rounds=EV_pass + V_fac, EV_rounds_pass=EV_pass, V_factories=V_fac, V_full_rounds=cum[c_end] / TPR,
           peak=int(live.max()), c_end=c_end, factory_blocks=len(blocks),
           factory_qudits=sorted(set(len(b['qudits']) for b in blocks)),
           factory_ticks=sorted(set(b['ticks'] for b in blocks)), factory_attempts_per_shot=att,
           completed_first_tick=(ftf != '-'), shots=shots, ticks_per_round=TPR)
json.dump(res, open(out, 'w'), default=float)
print('%s: pass %.0f qudit-rounds per attempt (full %.0f), factories %.0f (%.1f block attempts per shot), total %.0f' % (
    pir.split('/')[-1], EV_pass, cum[c_end] / TPR, V_fac, att, EV_pass + V_fac))
