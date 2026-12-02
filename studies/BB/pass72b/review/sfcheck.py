"""Reviewer: recount pass72b's single-fault files (single72.py output): shots, faults, accepted, accepted and wrong,
and whether any fault's accept verdict differs between its three outcome draws. Also checks that the 5e-4 and 1e-3
PIRs of a noise model differ only in their rates.   python sfcheck.py"""
import collections
import glob
import re

import numpy as np

B = '@QCAT_ROOT@/studies/BB/pass72b'
for n in ('SD6', 'SI1000'):
    fs = sorted(glob.glob('%s/out/single/sf.%s.0.001.t*.npz' % (B, n)))
    d = [np.load(f) for f in fs]
    st = np.concatenate([x['status'] for x in d])
    F = np.concatenate([x['F'] for x in d])
    loc = np.concatenate([x['loc'] for x in d])
    k = np.concatenate([x['k'] for x in d])
    acc = st == 0
    v = collections.defaultdict(set)
    for l, kk, a in zip(loc.tolist(), k.tolist(), acc.tolist()):
        v[(l, kk)].add(a)
    print(n, 'shots', len(st), 'faults', len(v), 'accepted', int(acc.sum()), 'wrong', int((acc & (1 - F > 1e-6)).sum()),
          'status', {int(s): int((st == s).sum()) for s in np.unique(st)},
          'mixed verdicts', sum(1 for x in v.values() if len(x) > 1))
    norm = []
    for p in ('0.0005', '0.001'):
        lines = [re.sub(r'^([QTH][A-Z0-9]+) [0-9.eE-]+ ', r'\1 R ', l) for l in open('%s/pir/p72b_%s_%s.pir' % (B, n, p))
                 if not l.startswith('#')]
        norm.append([l for l in lines if not l.startswith('# noise')])
    diff = [i for i, (a, b) in enumerate(zip(*norm)) if a != b]
    print(n, 'PIR lines', len(norm[0]), len(norm[1]), 'lines differing beyond rates', len(diff), diff[:3])
