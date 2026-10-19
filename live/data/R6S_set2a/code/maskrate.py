"""Masking rate of persistent catalyst errors per slot, measured on engine shots (agent R6S): among shots where one
qutrit's column is flagged in slots k-1 and k+1 of a sector, the fraction with slot k empty (the error's flag
cancelled by a readout-type event).  The posterior models this as m_k = mu_k / 2 (fitted isolated-flag rate).
    python3 maskrate.py <pir> <mu.json> <shots.jsonl> [max_rows]"""
import json, sys
import numpy as np
sys.path.insert(0, '/tmp/claude-0/decstudy/R4S_set2a/code')
import r4env  # noqa
from slots import Slots
pir, fmu, fj = sys.argv[1:4]
mx = int(sys.argv[4]) if len(sys.argv) > 4 else 10 ** 9
SL = Slots(pir)
mu = json.load(open(fmu))
dets = []
with open(fj) as fh:
    for l in fh:
        if '"fin"' not in l:
            continue
        d = json.loads(l)
        dets.append(d['det'])
        if len(dets) >= mx:
            break
D = np.zeros((len(dets), 402), np.uint8)
for k, x in enumerate(dets):
    D[k, x] = 1
CC = SL.colcodes(SL.codes(D))
print('rows', len(dets))
for s in 'XZ':
    c = CC[s]
    K = c.shape[1]
    out = []
    for k in range(1, K - 1):
        sand = (c[:, k - 1] >= 0) & (c[:, k - 1] == c[:, k + 1])
        n = int(sand.sum())
        emp = int((sand & (c[:, k] == -1)).sum())
        same = int((sand & (c[:, k] == c[:, k - 1])).sum())
        out.append('%d:%d/%d=%.2g(m %.2g)' % (k, emp, n, emp / max(n, 1), mu[s][k] / 2))
    iso = []
    for k in range(K):
        f = (c[:, k] >= 0)
        others = np.zeros(len(c), bool)
        for kk in range(K):
            if kk != k:
                others |= (c[:, kk] == c[:, k]) & f
        iso.append('%.2g' % ((f & ~others).sum() / (len(c) * SL.n)))
    print(s, 'masked / sandwiched:', ' '.join(out))
    print(s, 'isolated single-column flag rate per qutrit:', ' '.join(iso))
