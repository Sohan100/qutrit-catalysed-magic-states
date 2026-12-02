"""Validation (c) of the hand-off (agent G12): F identity on the no-growth shots.  With all hand-off noise off, the
composed shot must reproduce the pass's stored fidelity exactly (stored decode, frame injection, frame update).
    python3 val_fid.py set2 <pir> <chunk_stem> [limit]
    python3 val_fid.py set1 <pir> <accepted.jsonl(.gz)> <engine.json> [limit]"""
import os, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hsim

kind, pir = sys.argv[1], sys.argv[2]
H = hsim.Handoff(pir, os.environ.get('HANDOFF_CIRC', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/circ'), verbose=False)
if kind == 'set2':
    lim = int(sys.argv[4]) if len(sys.argv) > 4 else None
    sh = hsim.PassShotsBB(sys.argv[3], limit=lim)
else:
    lim = int(sys.argv[5]) if len(sys.argv) > 5 else None
    sh = hsim.PassShotsSet1(sys.argv[3], sys.argv[4], limit=lim)
o = H.process(sh, seed=1, noiseless=True, decode_all=True)
dF = np.abs(o['F_stored'] - sh.F)
fired = (o['ps_src'] | o['ps_cat']).sum()
print('%s: %d shots, hand-off detectors fired (SRC/CAT) %d, max |F - F_pass| %.2e, target predictions nonzero %d' % (
    os.path.basename(pir), len(dF), fired, dF.max(), int((o['predX_t'] | o['predZ_t']).sum())))
