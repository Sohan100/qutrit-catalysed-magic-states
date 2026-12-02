"""Failures of the hand-off chunks (agent G12): for every accepted shot with 1 - F > 1e-6 under a rule, whether the
pass alone (stored decode, ideal final round) also fails on that shot, the pass score, the target gaps and whether
the pass was re-decoded.    python3 failures.py [glob]"""
import glob, os, sys
import numpy as np
OUT = '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff'
pat = sys.argv[1] if len(sys.argv) > 1 else '%s/s2*.npz' % OUT
tot = {}
for f in sorted(glob.glob(pat)):
    z = np.load(f)
    if 'compact' in z.files:
        continue
    for rule in ('simple', 'better'):
        F = z[rule + '_F']; ok = np.isfinite(z[rule + '_est'])
        bad = ok & (1 - np.nan_to_num(F, nan=1.0) > 1e-6)
        pb = (1 - z['F_pass0']) > 1e-6
        nb = int(bad.sum())
        both = int((bad & pb).sum()); own = nb - both
        key = rule
        t = tot.setdefault(key, [0, 0, 0])
        t[0] += nb; t[1] += both; t[2] += own
        if nb:
            for i in np.flatnonzero(bad):
                print('%-28s %-6s pass-alone-fails %d  est_pass %.3g  est_t %.3g  gapX %.1f gapZ %.1f  redec %d' % (
                    os.path.basename(f), rule, pb[i], z[rule + '_est_pass'][i], z['est_t'][i], z['gapX_t'][i],
                    z['gapZ_t'][i], z[rule + '_redec'][i]))
for k, v in tot.items():
    print('rule %s: %d failures, %d also fail in the pass alone, %d new' % (k, *v))
