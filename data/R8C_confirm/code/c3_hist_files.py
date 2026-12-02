"""R8C3: c3_hist summary (same format as the laptop c3_hist.py) of explicit cultivation npz files (cloud runs).
    python3 c3_hist_files.py <noise> <d1> <p> <out.json> <npz> ..."""
import sys, os, json
import numpy as np
W = 0.02
noise, d1, p, out_f, fs = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4], sys.argv[5:]
nt = 0; acc = {}; fails = []; files = []
for f in fs:
    z = np.load(f)
    assert str(z['noise']) == noise and int(z['d1']) == d1 and abs(float(z['p']) - float(p)) < 1e-15 and not f.endswith('partial.npz')
    n = int(z['n_total']); gap = np.asarray(z['gap'], float); F = np.asarray(z['F'], float)
    b = np.clip(1 - F, 0, None)
    idx = np.floor(gap / W).astype(np.int64)
    u, inv, c = np.unique(idx, return_inverse=True, return_counts=True)
    kf = np.bincount(inv, weights=(b > 1e-6).astype(float), minlength=len(u))
    sb = np.bincount(inv, weights=b, minlength=len(u))
    for a_, n_, k_, s_ in zip(u, c, kf, sb):
        e = acc.setdefault(int(a_), [0, 0, 0.0]); e[0] += int(n_); e[1] += int(k_); e[2] += float(s_)
    fails += [[float(g), float(x)] for g, x in zip(gap[b > 1e-6], b[b > 1e-6])]
    nt += n; files.append(['cloud/' + os.path.basename(f), n, len(gap)])
res = dict(meta=dict(noise=noise, d1=d1, p=float(p)), W=W, n_total=nt, n_acc=int(sum(e[0] for e in acc.values())), files=files,
           EV=None, EV_src=None, bins=[[k] + acc[k] for k in sorted(acc)], fails=sorted(fails, reverse=True))
json.dump(res, open(out_f, 'w'))
print(noise, d1, p, 'files', len(files), 'attempts', nt, 'accepted', res['n_acc'], 'failures', len(fails))
