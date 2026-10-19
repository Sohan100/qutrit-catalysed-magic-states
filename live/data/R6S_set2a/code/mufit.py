"""Readout-type event rates of the Steane slots, fitted without the isolation bias (agent R6S).
steanepost2.fit_mu counts single-column flags of a qutrit flagged in no other slot of the sector; in completed rows the
catalyst sectors fill up with persistent errors (late slots are empty in only 15 to 30% of rows under SI1000), so that
count falls from 6e-3 at slot 0 to 1.6e-3 at the last slot while the readout error rate is flat (TXERR 5p on every
block qutrit).  Here mu_k = (rows whose sector is empty in every slot but k and single-column at k) / (rows whose
sector is empty in every slot but k) / n.  Label free (slot codes only).
    python3 mufit.py <pir> <out.json> <shots.jsonl[.gz]> [...]"""
import gzip, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
for _p in ('/tmp/claude-0/decstudy/R4S_set2a/code', os.path.join(HERE, '..', '..', 'R4S_set2a', 'code')):
    if os.path.isdir(_p):
        sys.path.insert(0, _p)
import r4env  # noqa
from slots import Slots
pir, out = sys.argv[1], sys.argv[2]
SL = Slots(pir)
ids = sorted(set(int(x) for s in 'XZ' for _, a in SL.sl[s] for x in a))
pos = {d: i for i, d in enumerate(ids)}
cnt = {s: np.zeros(SL.K[s]) for s in 'XZ'}
den = {s: np.zeros(SL.K[s]) for s in 'XZ'}
nrow = 0
for f in sys.argv[3:]:
    op = gzip.open if f.endswith('.gz') else open
    rows = []
    with op(f, 'rt') as fh:
        for l in fh:
            if '"fin"' not in l:
                continue
            i = l.index('"det":[') + 7
            j = l.index(']', i)
            rows.append([pos[int(x)] for x in l[i:j].split(',') if x and int(x) in pos])
    D = np.zeros((len(rows), 402), np.uint8)
    full = np.zeros((len(rows), len(ids)), np.uint8)
    for k, r in enumerate(rows):
        full[k, r] = 1
    D[:, ids] = full
    CC = SL.colcodes(SL.codes(D))
    for s in 'XZ':
        c = CC[s]
        ne = (c != -1).sum(axis=1)
        for k in range(SL.K[s]):
            others_empty = (ne - (c[:, k] != -1)) == 0
            den[s][k] += others_empty.sum()
            cnt[s][k] += (others_empty & (c[:, k] >= 0)).sum()
    nrow += len(rows)
mu = {s: [float(x) for x in cnt[s] / np.maximum(den[s], 1) / SL.n] for s in 'XZ'}
json.dump(dict(mu, rows=nrow, den={s: [int(x) for x in den[s]] for s in 'XZ'}, files=[os.path.basename(f) for f in sys.argv[3:]]),
          open(out, 'w'))
for s in 'XZ':
    print(s, ' '.join('%.4f' % x for x in mu[s]))
