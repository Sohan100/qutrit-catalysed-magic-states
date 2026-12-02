"""Paired check (agent R5K): rule K0 of summ_r5h on a run_r5h.py output against the Z2G decisions (K0 on the run_r4h.py
output) of the same pass chunk and hand-off seed.  Same circuit and RNG path, so the accepted sets, the scores and F
must agree shot for shot.
    python3 cmp_k0.py <run_r4h npz> <run_r5h npz> <noise>"""
import os, sys
import numpy as np
for c in ('@QCAT_ROOT@/studies/R5H_handoff2/code3', os.path.expanduser('~/mnt/qcat/studies/R5H_handoff2/code3')):
    if os.path.isdir(c):
        sys.path.insert(0, c)
        D = os.path.dirname(os.path.dirname(c))
import summ_r5h as SR
f4, f5, nz = sys.argv[1:4]
safe_path = D + '/R4H_handoff/code/full_safe_pairs_%s.json' % nz
for W in (20.0, 30.0):
    out = []
    for f in (f4, f5):
        o, nt, vh, fs, rr = SR.load([f])
        R, frac = SR.rules(o, W, SR.safe_set(safe_path, fs))
        out.append((o, nt, vh, R, rr))
    (o4, n4, v4, R4, r4), (o5, n5, v5, R5, r5) = out
    same_shots = np.array_equal(o4['shot'], o5['shot'])
    e4, b4 = R4['K0']; e5, b5 = R5['K0']
    a4, a5 = np.isfinite(e4), np.isfinite(e5)
    print('W %d: n_total %d / %d, r %s / %s, pass-OK %d / %d, same shot list %s' % (W, n4, n5, r4, r5, len(o4['shot']), len(o5['shot']), same_shots))
    if same_shots:
        both = a4 & a5
        print('   K0 accepted: Z2G %d, r5h %d, both %d, only Z2G %d, only r5h %d; max |est diff| on both %.3g; max |F diff| %.3g' % (
            a4.sum(), a5.sum(), both.sum(), (a4 & ~a5).sum(), (a5 & ~a4).sum(),
            float(np.max(np.abs(e4[both] - e5[both]))) if both.any() else 0.0,
            float(np.max(np.abs(b4[both] - b5[both]))) if both.any() else 0.0))
        e1, b1 = R5['K1']
        a1 = np.isfinite(e1)
        print('   K1 accepted %d (K0 %d, extra %d), failures K0 %d, K1 %d (1 - F > 1e-6)' % (
            a1.sum(), a5.sum(), (a1 & ~a5).sum(), int((a5 & (b5 > 1e-6)).sum()), int((a1 & (b1 > 1e-6)).sum())))
    print('   V_handoff %.4g / %.4g' % (v4, v5))
