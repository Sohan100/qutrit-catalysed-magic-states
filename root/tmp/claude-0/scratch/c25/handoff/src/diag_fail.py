"""Diagnose hand-off failures of one set-2 chunk (agent G12): reruns the chunk with the production seed and prints,
for every accepted shot with a wrong output under a rule, which logical flips and the parts of the prediction.
    python3 diag_fail.py <pir> <chunk_stem> <seed> [rule]"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hsim
from post.decoders import fidelity

pir, stem, seed = sys.argv[1], sys.argv[2], int(sys.argv[3])
rule = sys.argv[4] if len(sys.argv) > 4 else 'simple'
H = hsim.Handoff(pir, '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/circ', verbose=False)
_run = H.run
def run_keep(*a, **k):
    d, ob = _run(*a, **k)
    H.last_det = d
    return d, ob
H.run = run_keep
sh = hsim.PassShotsBB(stem)
o = H.process(sh, seed)
M = hsim.rule_masks(o)[rule]
acc = M['acc'] & M['keepX'] & M['keepZ']
a = o['a_h'] ^ sh.predX; b = o['b_h'] ^ sh.predZ
F = fidelity(sh.psi, a, b)
bad = np.flatnonzero(acc & (1 - F > 1e-6) & np.isfinite(sh.est))
print('accepted %d (no re-decode), failures %d' % (acc.sum(), len(bad)))
cls = H.cls
for i in bad:
    d = np.flatnonzero(H.last_det[i])
    from collections import Counter
    print('   fired detectors by class:', dict(Counter(cls[d])), ' TGT sectors:', dict(Counter(np.array(H.meta['det_sector'])[d])))
    print('shot %d: a=%d b=%d | obs0 %d obs1 %d predX_t %d predZ_t %d predX_pass %d predZ_pass %d | gapX %.1f gapZ %.1f '
          '| est_pass %.2g | F %.3f' % (i, a[i], b[i], o['obs0'][i], o['obs1'][i], o['predX_t'][i], o['predZ_t'][i],
                                       sh.predX[i], sh.predZ[i], o['gapX_t'][i], o['gapZ_t'][i], sh.est[i], F[i]))
np.savez('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/tmp/diag_%s.npz' % os.path.basename(stem), bad=bad, a=a, b=b,
         fx=sh.fx[bad], fz=sh.fz[bad], psi=sh.psi[bad], det=H.last_det[bad])
