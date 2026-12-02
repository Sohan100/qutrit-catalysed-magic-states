"""R8C3: cult_hist summary of every finished exact-T cultivation npz of one (noise, d1, p) from R8C's cult folder, the
campaign outputs and R7V's chunks (no partial files), plus EV per attempt (qudit-rounds, R7V's units) from R7V's chunk:
EV = sum(hist.sum(0) * vol_qt_total) / n_total / vol_tpr.  Per 0.02 dB gap bin [bin, shots, failures (1 - F > 1e-6),
sum of 1 - F]; fails = every [gap, 1 - F] with 1 - F > 1e-6; per-file n_total and seed.
    python3 c3_hist.py <noise> <d1> <p> <out.json>"""
import sys, os, json, glob
import numpy as np
W = 0.02
noise, d1, p, out_f = sys.argv[1], int(sys.argv[2]), sys.argv[3], sys.argv[4]
D = os.path.expanduser('~/mnt/qcat/data')
pat = '%s_d%d_p%s_s*.npz' % (noise, d1, p)
fs = sorted(set(glob.glob(os.path.join(D, 'R8C_confirm/cult', pat)) + glob.glob(os.path.join(D, 'R5C_campaign/cult/out', pat))
                + glob.glob(os.path.join(D, 'R7V_cultvol/out', pat))))
fs = [f for f in fs if not f.endswith('.partial.npz')]
nt = 0; acc = {}; fails = []; files = []; seeds = []; EV = None; evinfo = None
for f in fs:
    try:
        z = np.load(f)
        n = int(z['n_total']); gap = np.asarray(z['gap'], float); F = np.asarray(z['F'], float); sd = int(z['seed'])
        assert str(z['noise']) == noise and int(z['d1']) == d1 and abs(float(z['p']) - float(p)) < 1e-15
    except Exception as e:
        print('skip', f, e); continue
    if sd in seeds:
        print('duplicate seed', sd, f); continue
    if 'vol_qt_total' in z.files:
        h = z['hist'].sum(0)
        assert int(h.sum()) == n, (int(h.sum()), n)
        EV = float((h * z['vol_qt_total']).sum() / n / float(z['vol_tpr']))
        evinfo = dict(file=os.path.basename(f), n_total=n, n_acc=int(h[-1]))
    b = np.clip(1 - F, 0, None)
    idx = np.floor(gap / W).astype(np.int64)
    u, inv, c = np.unique(idx, return_inverse=True, return_counts=True)
    kf = np.bincount(inv, weights=(b > 1e-6).astype(float), minlength=len(u))
    sb = np.bincount(inv, weights=b, minlength=len(u))
    for a_, n_, k_, s_ in zip(u, c, kf, sb):
        e = acc.setdefault(int(a_), [0, 0, 0.0]); e[0] += int(n_); e[1] += int(k_); e[2] += float(s_)
    fails += [[float(g), float(x)] for g, x in zip(gap[b > 1e-6], b[b > 1e-6])]
    nt += n; files.append([os.path.relpath(f, D), n, len(gap)]); seeds.append(sd)
res = dict(meta=dict(noise=noise, d1=d1, p=float(p)), W=W, n_total=nt, n_acc=int(sum(e[0] for e in acc.values())), files=files,
           EV=EV, EV_src=evinfo, bins=[[k] + acc[k] for k in sorted(acc)], fails=sorted(fails, reverse=True))
json.dump(res, open(out_f, 'w'))
print(noise, d1, p, 'files', len(files), 'attempts', nt, 'accepted', res['n_acc'], 'failures', len(fails), 'EV', EV)
