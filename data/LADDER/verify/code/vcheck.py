"""Cross-check of the forcemulti-on-zero-rates runs against `trace` on the original circuit (verify/, Oct 25 2026).

    python3 vcheck.py <design> <runs json from n1.py> <list indices comma> <nseeds> <seed0>

For each chosen list: every FAULT line of the trace must name our location (op, tick, qudits), and the accepted,
failing and score-blind fractions over nseeds trace seeds are printed next to the forcemulti ones.
"""
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vpir import Pir  # noqa: E402
import vrun  # noqa: E402

design, rj, which, nseeds, seed0 = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
src = vrun.pir_path(design)
P = Pir(src)
outer = json.load(open(src[:-4] + '.outer.json'))
R = json.load(open(rj))
qubits_outer = [int(x) for x in open(src).read().split('OUTERDATA')[1].split('\n')[0].split()]
D = vrun.Dec(src, vrun.QPRIOR['SD6'], None, '%s/runs/f1_%s.json' % (vrun.VER, design))
for k in [int(x) for x in which.split(',')]:
    m = R['lists'][k]
    shots = []
    for s in range(nseeds):
        txt = vrun.run_trace(src, m['faults'], seed0 + s, 'vcheck_tmp')
        if s == 0:
            fl = [l for l in txt.split('\n') if l.startswith('FAULT')]
            for f, L in zip(fl, [P.locs[int(x.split()[0][1:])] for x in m['faults']]):
                d = dict(kv.split('=') for kv in f.split()[1:] if '=' in kv)
                okk = int(d['loc']) == L['loc'] and d['op'] == L['op'] and int(d['tick']) == L['tick']
                print('  ', f, '| ours: loc %d %s t%d q%s' % (L['loc'], L['op'], L['tick'], L['q']), 'OK' if okk else 'MISMATCH')
        sh = vrun.trace_to_shot(txt, qubits_outer)
        sh['s'] = s
        shots.append(sh)
    p = '%s/runs/vcheck_%s_%d.jsonl' % (vrun.VER, design, k)
    with open(p, 'w') as f:
        for sh in shots:
            f.write(json.dumps(sh) + '\n')
    r = D.decode(p)
    fail = r['ok'] & (1 - r['F'] > 1e-6)
    print('list %d %s: trace acc %.3f fail %.3f blind %.3f (n=%d) | forcemulti acc %.3f fail %.3f blind %.3f (n=%d)' % (
        k, m['faults'], r['ok'].mean(), fail.mean(), (fail & (r['g'] >= 85)).mean(), nseeds,
        m['accepted'] / m['n'], m['acc_fail'] / m['n'], m['blind85'] / m['n'], m['n']))
    print('   trace F of failures', sorted(set(np.round(r['F'][fail], 4))), 'g range',
          (r['g'][fail].min(), r['g'][fail].max()) if fail.any() else None)
