"""Reviewer: recompute the production numbers of pass72 from its chunk files (independent of score72.py):
yield, P at the loosest cut, failures, which failures the first stage leaves unflagged under rules a and b, and the
full forced gaps of the failures (failgap.npz).

    python verify_prod.py <prod dir>
"""
import glob
import json
import os
import sys

import numpy as np

DB = 10.0 / np.log(10.0)
pdir = sys.argv[1]
for noise, p in (('SD6', '0.0005'), ('SD6', '0.001'), ('SI1000', '0.0005'), ('SI1000', '0.001')):
    N = 0
    Fs, fa, fb, fgap, chunks = [], [], [], [], []
    for f in sorted(glob.glob(os.path.join(pdir, 'p72.%s.%s.s*.dec.npz' % (noise, p)))):
        stem = f[:-8]
        z = np.load(f)
        N += int(z['n_total'])
        F = z['F']
        st = np.load(stem + '.stage1.npz')
        a = st['flag'].astype(bool)
        b = a.copy()
        if os.path.exists(stem + '.stage1b.npz'):
            b |= np.load(stem + '.stage1b.npz')['disagree'].astype(bool)
        g = np.full(len(F), np.nan)
        if os.path.exists(stem + '.failgap.npz'):
            gz = np.load(stem + '.failgap.npz')
            g[gz['rows']] = gz['gap'] * DB
        Fs.append(F)
        fa.append(a)
        fb.append(b)
        fgap.append(g)
        chunks.append(os.path.basename(stem))
    F = np.concatenate(Fs)
    a = np.concatenate(fa)
    b = np.concatenate(fb)
    g = np.concatenate(fgap)
    fail = (1 - F) > 1e-6
    out = dict(point='%s %s' % (noise, p), chunks=chunks, attempts=N, accepted=len(F), yield_=len(F) / N,
               P_loose=float(np.mean(1 - F)), failures=int(fail.sum()),
               infid_of_failures=sorted(set(np.round(1 - F[fail], 3).tolist())),
               flagged_a=int(a.sum()), flagged_b=int(b.sum()),
               fail_unflagged_a=int((fail & ~a).sum()), fail_unflagged_b=int((fail & ~b).sum()),
               fullgap_failures_dB=sorted(np.round(g[fail], 1).tolist()),
               fullgap_unflagged_b=sorted(np.round(g[fail & ~b], 1).tolist()),
               fullgap_unflagged_a=sorted(np.round(g[fail & ~a], 1).tolist()))
    print(json.dumps(out))
