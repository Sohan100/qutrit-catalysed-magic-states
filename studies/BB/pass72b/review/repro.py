"""Reviewer: rerun one production chunk with the same seed and logf=1, so that every shot also lists its faults, and
check that the rerun reproduces the production rows exactly (status, detectors, frames, psi). Keeps only the fault
lists of the catalyst-accepted rows (as a JSON dict s -> faults) to save space.

    python repro.py <noise> <p> <seed> <out.json>
"""
import gzip
import json
import os
import subprocess
import sys

import numpy as np

CODE = '@QCAT_ROOT@/studies/BB/pass72b/code'
sys.path.insert(0, CODE)
from accept72 import Rows  # noqa: E402

ENGINE = '@QCAT_ROOT@/studies/R12R_rtcorr/engine/protosim_r12'
P72 = '@QCAT_ROOT@/studies/BB/pass72b'

noise, p, seed, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
pir = '%s/pir/p72b_%s_%s.pir' % (P72, noise, p)
prod = '%s/out/prod/p72b.%s.%s.s%d.jsonl.gz' % (P72, noise, p, seed)
raw = out + '.raw.jsonl'
r = subprocess.run([ENGINE, pir, 'direct', 'shots=50000', 'seed=%d' % seed, 'abort=1', 'logf=1', 'out=' + raw],
                   capture_output=True, text=True, check=True)
new = [json.loads(l) for l in open(raw)]
old = [json.loads(l) for l in gzip.open(prod, 'rt')]
same = len(new) == len(old)
nd = 0
for a, b in zip(new, old):
    fl = a.pop('fl', None)
    if a != b:
        nd += 1
    a['fl'] = fl
R = Rows(pir)
sh = R.load([{k: v for k, v in d.items() if k != 'fl'} for d in new])
ok = np.flatnonzero(sh['ok'])
keep = [d for d in new if d.get('st') in ('accepted', 'completed') and 'fin' in d]
fl = {int(keep[i]['s']): keep[i]['fl'] for i in ok}
nf = [len(v) for v in fl.values()]
with gzip.open(out, 'wt') as fh:
    json.dump(dict(noise=noise, p=p, seed=seed, rows_new=len(new), rows_old=len(old), same_count=same,
                   rows_differ=nd, accepted=len(ok), faults=fl), fh)
os.remove(raw)
print(json.dumps(dict(noise=noise, p=p, seed=seed, rows_new=len(new), rows_old=len(old), rows_differ=nd,
                      accepted=len(ok), mean_nf_accepted=float(np.mean(nf)))), flush=True)
