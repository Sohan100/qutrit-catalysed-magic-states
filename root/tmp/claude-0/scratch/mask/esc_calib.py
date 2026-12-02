# escape-stage model (matching gap calibration times the multiplicity ratio R) against observed Monte Carlo failures
import sys, glob, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
for tag in ('SI1000_0.0005', 'SI1000_0.001', 'SI1000_0.002', 'SD6_0.0005', 'SD6_0.001'):
    for b in ('Z', 'X'):
        mcs = sorted(glob.glob('@QCAT_ROOT@/root/home/claude/work/protosim/runs/escape/mc_9x7_D15_r5_%s_%s_s*.npz' % (b, tag)))
        sfs = sorted(glob.glob('@QCAT_ROOT@/root/home/claude/work/protosim/runs/escape/soft_9x7_D15_r5_%s_%s_s*.npz' % (b, tag)))
        Z = [np.load(f) for f in mcs]
        g = np.concatenate([z['gap'].astype(float) for z in Z]); fl = np.concatenate([z['fail'] for z in Z]).astype(bool)
        S = [np.load(f) for f in sfs]
        sg = np.concatenate([s['gap'] for s in S]); sp = np.concatenate([s['pw'] for s in S])
        cal = 1 / (1 + 10 ** (g / 10)); scal = 1 / (1 + 10 ** (sg / 10))
        out = []
        prevR = None
        for c in (0, 10, 20, 30, 40, 50, 60):
            a = g >= c; sa = (sg >= c) & (sg > 0)
            R = max(1.0, sp[sa].sum() / scal[sa].sum()) if scal[sa].sum() > 0 else (prevR * 1.5 if prevR else 50.0)
            prevR = R
            out.append('%d:%d/%.1f' % (c, fl[a].sum(), cal[a].sum() * R))
        print('%-14s %s  n=%d  obs/pred %s' % (tag, b, len(g), '  '.join(out)))
