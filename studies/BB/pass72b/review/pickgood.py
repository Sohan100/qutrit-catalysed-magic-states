"""Reviewer: pick good (decoded right) production shots at 1e-3 whose beam-8 full gap is known, for the preset
Tesseract comparison: nv validation shots and nf flagged shots with full gap in [25, 70] dB, numpy seed 230030.
Prints chunk:row tokens.   python pickgood.py <noise> <nv> <nf>"""
import glob
import sys

import numpy as np

P = '@QCAT_ROOT@/studies/BB/pass72b/out/prod'
DB = 10.0 / np.log(10.0)
noise, nv, nf = sys.argv[1], int(sys.argv[2]), int(sys.argv[3])
rng = np.random.default_rng(230030 + (0 if noise == 'SD6' else 1))
val, fl = [], []
for f in sorted(glob.glob('%s/p72b.%s.0.001.s*.dec.npz' % (P, noise))):
    st = f[:-8]
    ch = int(st.split('.s')[-1])
    F = np.load(f)['F']
    for g, lst in (('.valgap.npz', val), ('.gap.npz', fl)):
        z = np.load(st + g)
        for r, gap in zip(z['rows'], z['gap'] * DB):
            if 1 - F[r] <= 1e-6 and (g == '.valgap.npz' or 25 <= gap <= 70):
                lst.append('%d:%d' % (ch, r))
pick = list(rng.choice(val, nv, replace=False)) + list(rng.choice(fl, nf, replace=False))
print(' '.join(pick))
