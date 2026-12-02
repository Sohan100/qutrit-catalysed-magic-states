"""Reviewer: yield and failures against the cut for a score with the full gap on every shot (extra72b.py's estimator,
splithalf.py's tail model), on all production data.   python cutcurve.py <out json>"""
import glob
import json
import os
import sys

import numpy as np

sys.argv = sys.argv[:2]
from splithalf import chunk, estimator, FAIL  # noqa: E402

P = '@QCAT_ROOT@/studies/BB/pass72b/out/prod'
sh = json.load(open('out/splithalf.json'))
res = {}
for noise, p in (('SD6', '0.0005'), ('SD6', '0.001'), ('SI1000', '0.0005'), ('SI1000', '0.001')):
    stems = [f[:-8] for f in sorted(glob.glob(os.path.join(P, 'p72b.%s.%s.s*.dec.npz' % (noise, p))))]
    cs = [chunk(s) for s in stems]
    d = {k: np.concatenate([c[k] for c in cs]) for k in ('F', 'fa', 'full', 'val')}
    N = sum(c['N'] for c in cs)
    at, _ = estimator(d, np.ones(len(d['F']), bool), N)
    tm = sh['%s %s' % (noise, p)]['tail_model']
    nacc = len(d['F'])
    rows = []
    for c in (0, 10, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70):
        k, n, Pm, Y = at(c)
        Pt = tm['A'] * 10 ** (-c / tm['s_dB_per_decade']) * nacc / n
        rows.append(dict(cut=c, Y=round(Y, 4), k=k, P_in_sample=Pm, P_tail_model=Pt))
    res['%s %s' % (noise, p)] = rows
    print(noise, p, json.dumps(rows))
json.dump(res, open(sys.argv[1], 'w'), indent=1)
