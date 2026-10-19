"""Diagnose hand-off failures of one set-1 run (agent G12): reprocesses the strict-accepted rows with the production
seeds and batches of run_chunk.py and prints every accepted shot with a wrong output under a rule.
    python3 diag_set1.py <pir> <acc.jsonl.gz> <engine.json> <seed> [rule]"""
import os, sys, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hsim, run_chunk
from post.decoders import fidelity

pir, acc, engf, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
rule = sys.argv[5] if len(sys.argv) > 5 else 'simple'
H = hsim.Handoff(pir, run_chunk.CIRC, verbose=False)
_run = H.run
def run_keep(*a, **k):
    d, ob = _run(*a, **k)
    H.last_det = d
    return d, ob
H.run = run_keep
import json
n_total = int(json.load(open(engf))['agg']['shots'])
cls = H.cls; sec = np.array(H.meta['det_sector'])
nf = 0
for k, b in enumerate(run_chunk.set1_batches(acc, n_total)):
    o = H.process(b, seed * 1000 + k)
    M = hsim.rule_masks(o)[rule]
    ok = M['acc'] & M['keepX'] & M['keepZ']
    a_ = o['a_h']; b_ = o['b_h']
    F = fidelity(b.psi, a_, b_)
    bad = np.flatnonzero(ok & (1 - F > 1e-6))
    for i in bad:
        d = np.flatnonzero(H.last_det[i])
        c = collections.Counter((str(cls[x]) + ('/' + str(sec[x]) if cls[x] == 'TGT' else '')) for x in d)
        print('batch %d shot %d: a=%d b=%d obs0 %d obs1 %d predX_t %d predZ_t %d gapX %.1f gapZ %.1f cat %s lab %s | %s' % (
            k, i, a_[i], b_[i], o['obs0'][i], o['obs1'][i], o['predX_t'][i], o['predZ_t'][i], o['gapX_t'][i],
            o['gapZ_t'][i], o['cat_obs'][i], o['cat_lab'][i], dict(c)), flush=True)
        nf += 1
print('failures', nf)
