"""R12R: real-time abort of an attempt whose RC correction has weight >= 2 (the syndrome of one RC cycle is not that of
a single Z error: at least two faults).  Applied to a split chunk: <tag>.jsonl (and <tag>.flag.jsonl if present)
rows get st 'aborted' at the RC tick; <tag>.engine.json counts are updated.   python3 rcfilter.py <tag> <pir>"""
import sys, json, os
sys.path.insert(0, '@QCAT_ROOT@/studies/R12R_rtcorr/code')
from rcmodel import rc_config
tag, pir = sys.argv[1], sys.argv[2]
tick_of = {i: t for i, t, m in rc_config(pir)}
n_ab = {}
for f in (tag + '.jsonl', tag + '.flag.jsonl'):
    if not os.path.exists(f):
        continue
    out = []
    for l in open(f):
        d = json.loads(l)
        bad = [e for e in d.get('rt', []) if e[0] >= 950 and len(e[1]) >= 2]
        if bad and d.get('st') in ('accepted', 'completed'):
            t = tick_of[bad[0][0]]
            d['st'] = 'aborted'; d['at'] = t; d['r12_w2'] = 1
            if f.endswith('.flag.jsonl') is False:
                n_ab[t] = n_ab.get(t, 0) + 1
            l = json.dumps(d) + '\n'
        out.append(l)
    open(f, 'w').write(''.join(out))
eng = json.load(open(tag + '.engine.json'))
a = eng['agg']
for t, n in n_ab.items():
    a['counts']['aborted'] += n
    a['counts']['completed'] -= n
    a['abort_hist'][str(t)] = a['abort_hist'].get(str(t), 0) + n
a['r12_rcfilter'] = n_ab
json.dump(eng, open(tag + '.engine.json', 'w'))
print('weight-2 RC aborts', n_ab)
