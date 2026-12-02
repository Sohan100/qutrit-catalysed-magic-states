"""P(Y) points of the set-2 hand-off under the X rules K0 (label check, = Z2G) and K1 (one cat-row mechanism) with the
Z2G Z rule (agent R5H, after summ_r4h.py).  Direct counts with dmc_lib (failures 1 - F > 1e-6, 90% Poisson limits).

    python3 summ_r5h.py <out.json> [--W 20] [--safe SI1000=<json>,SD6=<json>] [--ref <summ_r4h json>] <label>=<npz>[,...] ...
label: design.noise.p (design s2k or s2qj).  Files are run_r5h.py outputs (fields cat_res, x_ncat, ...) or run_r4h.py
outputs (rule K0 only, cat_ok = residual zero).
  K0  residual zero, min wX <= W, Z by Z2G
  K1  K0, or residual weight <= 2 and x0 with at most one cat-row mechanism and class(x0) = prediction, Z by Z2G
est = 0.75 min(pwX, .5) + min(pwZ, .5) + est_t.  Volume: (N_total EV_pass + n_passOK (V_main + r V_cat) / TPR) / N_acc."""
import glob, json, os, sys
import numpy as np
for d in ('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', os.path.expanduser('~/mnt/qcat/root/tmp/claude-0/scratch/c25/dmc'),
          '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc'):
    if os.path.isdir(d):
        sys.path.insert(0, d)
from dmc_lib import Point
from scipy.stats import binom
FAIL = 1e-6
YS = (0.2, 0.15, 0.1, 0.05, 0.03, 0.02, 0.015, 0.01, 0.007, 0.005, 0.003, 0.002, 0.001)
PS = (1e-3, 1e-4, 1e-5)
EVP = {('s2k', 'SI1000', '0.001'): 1121.8299613636364, ('s2k', 'SI1000', '0.0005'): 1354.72353,
       ('s2k', 'SD6', '0.001'): 1374.31973, ('s2k', 'SD6', '0.0005'): 1506.9863033333334}


def sign_p(g, l):
    n = g + l
    return 1.0 if n == 0 else float(min(1.0, 2 * binom.cdf(min(g, l), n, 0.5)))


KEYS = ('G', 'est_t', 'joint_pwX', 'joint_wX', 'jz_pwZ', 'jz_wZ', 'jz_pred', 'jz_c0', 'gx0', 'nfin', 'fin_single',
        'fin_mech', 'shot')


def load(files):
    out = {k: [] for k in KEYS + ('res', 'ncat', 'xc0', 'xpred', 'bad', 'zdec')}; out['chunk'] = []
    nt = 0; vh = 0.0; fs = None; rr = set()
    for ci, f in enumerate(files):
        z = np.load(f)
        for k in KEYS:
            out[k].append(z[k])
        S = len(z['shot'])
        if 'x_ncat' in z.files:
            out['res'].append(z['cat_res'].astype(np.int64)); out['ncat'].append(z['x_ncat'])
            out['xc0'].append(z['x_c0']); out['xpred'].append(z['joint_predX'])
            out['bad'].append(1 - np.nan_to_num(z['F_jz'], nan=1.0)); out['zdec'].append(z['z_dec'])
        else:          # run_r4h.py output: K0 only
            res = z['cat_res'].astype(np.int64)
            res[z['cat_ok']] = 0
            out['res'].append(res); out['ncat'].append(np.where(z['cat_ok'], 0, -1))
            out['xc0'].append(np.full(S, -1)); out['xpred'].append(np.zeros(S, np.uint8))
            out['bad'].append(1 - np.nan_to_num(z['F_jz'], nan=1.0)); out['zdec'].append(z['cat_ok'].astype(bool))
        out['chunk'].append(np.full(S, ci))
        nt += int(z['n_total']); rr.add(int(z['r']))
        vh += S * (float(z['V_main_full_ticks']) + int(z['r']) * float(z['V_cat_ticks'])) / float(z['TPR'])
        if fs is None:
            fs = dict(idx=z['fs_idx'], rows=z['fs_rows'], obs=z['fs_obs'])
    o = {}
    for k, v in out.items():
        if k == 'res':
            w = max(x.shape[1] for x in v)
            o[k] = np.concatenate([np.pad(x, ((0, 0), (0, w - x.shape[1]))) for x in v])
        else:
            o[k] = np.concatenate(v)
    return o, nt, vh, fs, sorted(rr)


def safe_set(path, fs):
    if not path:
        return set()
    d = json.load(open(path))
    key2idx = {}
    for i, j in enumerate(fs['idx']):
        r_ = tuple(int(x) for x in fs['rows'][i] if x >= 0)
        key2idx[(r_, int(fs['obs'][i]))] = int(j)
    out = set()
    for (r1, o1), (r2, o2) in d['safe_keys']:
        a = key2idx.get((tuple(r1), int(o1))); b = key2idx.get((tuple(r2), int(o2)))
        if a is not None and b is not None:
            out.add((min(a, b), max(a, b)))
    return out


def rules(o, W, safe):
    rw = o['res'].sum(axis=1)
    light = o['joint_wX'].min(axis=1) <= W
    k0x = (rw == 0) & light
    k1x = k0x | ((rw > 0) & (rw <= 2) & (o['ncat'] >= 0) & (o['ncat'] <= 1) & (o['xc0'] >= 0) &
                 (o['xc0'] == o['xpred']) & light)
    gauge = (o['gx0'] == o['G']) & (o['gx0'] >= 0)
    cls_ok = (o['jz_c0'] >= 0) & (o['jz_c0'] == o['jz_pred'])
    lightZ = o['jz_wZ'].min(axis=1) <= W
    zok = o['zdec'] & gauge & cls_ok & lightZ
    z1p = zok & (o['nfin'] >= 0) & (o['nfin'] <= 1)
    pair = np.zeros(len(rw), bool)
    for i in np.flatnonzero(zok & (o['nfin'] == 2) & o['fin_single']):
        a, b = sorted(int(x) for x in o['fin_mech'][i][:2])
        pair[i] = (a, b) in safe
    z2g = z1p | pair
    est = 0.75 * np.minimum(o['joint_pwX'], 0.5) + o['est_t'] + np.minimum(o['jz_pwZ'], 0.5)
    R = {'K0': (np.where(k0x & z2g, est, np.inf), o['bad']), 'K1': (np.where(k1x & z2g, est, np.inf), o['bad'])}
    frac = dict(res0=float((rw == 0).mean()), res12=float(((rw > 0) & (rw <= 2)).mean()),
                k1x_extra=float((k1x & ~k0x).mean()), z2g_given_k0x=float(z2g[k0x].mean()) if k0x.any() else None,
                z2g_given_k1extra=float(z2g[k1x & ~k0x].mean()) if (k1x & ~k0x).any() else None)
    return R, frac


def y_at_p(pt, t):
    n = len(pt.est)
    if not n:
        return None
    P = pt.cs[1:] / np.arange(1, n + 1)
    ok = np.flatnonzero(P <= t)
    return None if not len(ok) else pt.at_n(ok[-1] + 1)


def ids_at_yield(est, bad, nt, Y):
    n = int(np.ceil(Y * nt - 1e-9))
    acc = np.flatnonzero(np.isfinite(est))
    if n > len(acc) or n <= 0:
        return None, None
    oo = acc[np.argsort(est[acc], kind='stable')][:n]
    return set(oo.tolist()), set(oo[bad[oo] > FAIL].tolist())


def point_summary(est, bad, nt, V):
    pt = Point(est, bad, nt)
    acc = np.isfinite(est)
    rr = dict(n_acc=int(acc.sum()), Ymax=float(acc.sum() / nt), k_all=int((acc & (bad > FAIL)).sum()),
              at_y={}, y_at_p={}, V_max=(V / acc.sum() if V and acc.sum() else None))
    for Y in YS:
        x = pt.at_yield(Y)
        rr['at_y'][str(Y)] = None if x is None else dict(P=x['P'], P_lo=x.get('P_lo'), P_hi=x['P_hi'], k=x['k'],
                                                          n=x['n_acc'])
    for t in PS:
        x = y_at_p(pt, t)
        rr['y_at_p'][str(t)] = None if x is None else dict(Y=x['A'], k=x['k'], n=x['n_acc'],
                                                            V=(V / x['n_acc'] if V else None))
    fo = np.flatnonzero(acc & (bad > FAIL))
    rr['fail_est'] = sorted(float(est[i]) for i in fo)[:12]
    return rr


def main():
    a = sys.argv[1:]
    out = a[0]
    W = float(a[a.index('--W') + 1]) if '--W' in a else 20.0
    safe_paths = {}
    if '--safe' in a:
        for kv in a[a.index('--safe') + 1].split(','):
            k, v = kv.split('='); safe_paths[k] = v
    skip = set()
    for i, x in enumerate(a):
        if x in ('--W', '--safe'):
            skip |= {i, i + 1}
    res = {}
    for i, arg in enumerate(a[1:], 1):
        if i in skip or '=' not in arg:
            continue
        label, fl = arg.split('=', 1)
        files = [f for g in fl.split(',') for f in sorted(glob.glob(g))]
        if not files:
            continue
        design, noise, p = label.split('.', 2)
        design = design.split('_')[0]
        o, nt, vh, fs, rr_ = load(files)
        safe = safe_set(safe_paths.get(noise), fs)
        R, frac = rules(o, W, safe)
        evp = EVP.get((design, noise, p))
        V = nt * evp + vh if evp else None
        r = dict(files=[os.path.basename(f) for f in files], r=rr_, N_total=nt, n_pass_ok=len(o['shot']), frac=frac,
                 n_safe=len(safe), rules={n: point_summary(e, b, nt, V) for n, (e, b) in R.items()})
        e0, b0 = R['K0']; e1, b1 = R['K1']
        pr = {}
        for Y in YS:
            A0, F0 = ids_at_yield(e0, b0, nt, Y); A1, F1 = ids_at_yield(e1, b1, nt, Y)
            if A0 is None or A1 is None:
                continue
            g, l = len(F1 - F0), len(F0 - F1)
            pr[str(Y)] = dict(k0=len(F0), k1=len(F1), gained=g, lost=l, changed=len(A1 - A0), p=sign_p(g, l))
        f0 = np.isfinite(e0) & (b0 > FAIL); f1 = np.isfinite(e1) & (b1 > FAIL)
        pr['all'] = dict(acc0=int(np.isfinite(e0).sum()), acc1=int(np.isfinite(e1).sum()), k0=int(f0.sum()),
                         k1=int(f1.sum()), gained=int((f1 & ~f0).sum()), lost=int((f0 & ~f1).sum()),
                         p=sign_p(int((f1 & ~f0).sum()), int((f0 & ~f1).sum())))
        r['paired_K1_vs_K0'] = pr
        res[label] = r
        print('== %s: %d files, r %s, N_total %d, pass-OK %d; %s; safe pairs %d' % (
            label, len(files), rr_, nt, len(o['shot']), {k: (round(v, 4) if v is not None else None) for k, v in frac.items()}, len(safe)))
        for name, rr in r['rules'].items():
            yp = rr['y_at_p']
            print('   %s acc %5d Ymax %.5f k_all %d  Y@P=1e-4 %s  Y@P=1e-5 %s  V/acc %s  fail est %s' % (
                name, rr['n_acc'], rr['Ymax'], rr['k_all'],
                ('%.5f (k %d)' % (yp['0.0001']['Y'], yp['0.0001']['k'])) if yp['0.0001'] else '-',
                ('%.5f (k %d)' % (yp['1e-05']['Y'], yp['1e-05']['k'])) if yp['1e-05'] else '-',
                ('%.3g' % rr['V_max']) if rr['V_max'] else '-', ['%.2g' % x for x in rr['fail_est'][:6]]))
        print('   paired K1 vs K0: %s' % pr['all'])
    json.dump(res, open(out, 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
