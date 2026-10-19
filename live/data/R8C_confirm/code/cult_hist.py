"""Compact summary of exact-T cultivation chunks (run_cult.py npz: n_total, gap and F of every accepted attempt), so
that laptop and cloud samples can be pooled.  Per 0.02 dB gap bin: [bin, shots, failures (1 - F > 1e-6), sum of 1 - F],
plus every shot with 1 - F > 1e-6 as [gap, 1 - F].  Ranking (R7D cult_yap.py): larger gap first.
    python cult_hist.py <out.json> <npz> ...      (all npz of one noise, d1, p)"""
import sys, json, os
import numpy as np
W = 0.02
out_f, fs = sys.argv[1], sys.argv[2:]
nt = 0; acc = {}; fails = []; files = []; meta = None
for f in fs:
    try:
        z = np.load(f)
        n = int(z['n_total']); gap = np.asarray(z['gap'], float); F = np.asarray(z['F'], float)
    except Exception as e:
        print('skip', f, e); continue
    m = dict(noise=str(z['noise']), d1=int(z['d1']), p=float(z['p'])) if 'noise' in z.files else None
    if meta is None:
        meta = m
    elif m is not None and m != meta:
        sys.exit('mixed points %s %s' % (meta, m))
    b = np.clip(1 - F, 0, None)
    idx = np.floor(gap / W).astype(np.int64)
    u, inv, c = np.unique(idx, return_inverse=True, return_counts=True)
    kf = np.bincount(inv, weights=(b > 1e-6).astype(float), minlength=len(u))
    sb = np.bincount(inv, weights=b, minlength=len(u))
    for a_, n_, k_, s_ in zip(u, c, kf, sb):
        e = acc.setdefault(int(a_), [0, 0, 0.0]); e[0] += int(n_); e[1] += int(k_); e[2] += float(s_)
    fails += [[float(g), float(x)] for g, x in zip(gap[b > 1e-6], b[b > 1e-6])]
    nt += n; files.append(os.path.basename(f))
res = dict(meta=meta, W=W, n_total=nt, n_acc=int(sum(e[0] for e in acc.values())), files=files,
           bins=[[k] + acc[k] for k in sorted(acc)], fails=sorted(fails, reverse=True))
json.dump(res, open(out_f, 'w'))
print(out_f, meta, 'files', len(files), 'attempts', nt, 'accepted', res['n_acc'], 'failures', len(fails))
