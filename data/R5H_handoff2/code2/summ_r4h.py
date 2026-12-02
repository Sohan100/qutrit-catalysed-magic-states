"""P(Y) points of the set-2b hand-off under jointX (adopted), jointXG, Z1 (distance 4, trade-off only), Z1G and Z2G
on the same hand-off shots (agent R4H).  Direct counts with dmc_lib (failures 1 - F > 1e-6, 90% Poisson limits).

    python3 summ_r4h.py <out.json> [--W 20] [--safe SI1000=<json>,SD6=<json>] <label>=<npz>[,<npz>...] ...
label: design.noise.p.  Rules (all keep the label check cat_ok and the X sector of the joint decoder, min wX <= W):
  jointX : D'_X = 0, Z by the production pass decoder with a zero final round (jx_*)
  jointXG: jointX and the gauge check (x0 of the joint Z decoder explains G)
  Z1     : D'_X zero or one column of H_X, Z by the joint decoder (agent B, distance 4)
  Z1G    : x0 explains G, at most one final-slice mechanism in x0 and it lies in the final slice only, x0's class =
           predicted class, Z by the joint decoder
  Z2G    : Z1G or (x0 holds exactly two final-slice mechanisms forming a safe pair, gauge and class as Z1G)
est = 0.75 min(pwX, .5) + min(pwZ, .5) + est_t.  Volume: (N_total EV_pass + n_passOK (V_main + r V_cat) / TPR) / N_acc
in qubit-rounds, every hand-off run to its end (decisions at the end)."""
import glob, json, os, sys
import numpy as np
for d in ('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', os.path.expanduser('~/mnt/qcat/root/tmp/claude-0/scratch/c25/dmc'),
          '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc'):
    if os.path.isdir(d):
        sys.path.insert(0, d)
from dmc_lib import Point
from scipy.stats import binom
FAIL = 1e-6
YS = (0.1, 0.05, 0.03, 0.01, 0.005, 0.003, 0.002, 0.001)
PS = (1e-4, 1e-5, 3e-6, 1e-6)
EVP = {('s2k', 'SI1000', '0.001'): 1121.8299613636364, ('s2k', 'SI1000', '0.0005'): 1354.72353,
       ('s2k', 'SD6', '0.001'): 1374.31973, ('s2k', 'SD6', '0.0005'): 1506.9863033333334}


def sign_p(g, l):
    n = g + l
    return 1.0 if n == 0 else float(min(1.0, 2 * binom.cdf(min(g, l), n, 0.5)))


def load(files):
    keys = ('cat_ok', 'dp_x', 'G', 'est_t', 'joint_pwX', 'joint_wX', 'jx_pwZ', 'jx_wZ', 'jz_pwZ', 'jz_wZ', 'jz_pred',
            'jz_c0', 'gx0', 'nfin', 'fin_single', 'fin_mech', 'F_jx', 'F_jz', 'est_pass0', 'F_pass0', 'shot', 'cat_res')
    out = {k: [] for k in keys}; out['chunk'] = []
    nt = 0; vh = 0.0; fs = None
    for ci, f in enumerate(files):
        z = np.load(f)
        zz = {k: z[k] for k in keys}
        if not np.isfinite(zz['jx_wZ']).any():
            # run made with --nojx (cloud check): jointX's Z decode taken from the joint Z decoder on this file's shots
            zz['jx_wZ'] = zz['jz_wZ']; zz['jx_pwZ'] = zz['jz_pwZ']; zz['F_jx'] = zz['F_jz']
        for k in keys:
            out[k].append(zz[k])
        out['chunk'].append(np.full(len(z['cat_ok']), ci))
        nt += int(z['n_total'])
        vh += len(z['cat_ok']) * (float(z['V_main_full_ticks']) + int(z['r']) * float(z['V_cat_ticks'])) / float(z['TPR'])
        if fs is None:
            fs = dict(idx=z['fs_idx'], rows=z['fs_rows'], obs=z['fs_obs'])
    o = {k: np.concatenate(v) for k, v in out.items()}
    return o, nt, vh, fs


def safe_set(path, fs):
    if not path:
        return set()
    d = json.load(open(path))
    key2idx = {}
    for i, j in enumerate(fs['idx']):
        rr = tuple(int(x) for x in fs['rows'][i] if x >= 0)
        key2idx[(rr, int(fs['obs'][i]))] = int(j)
    out = set()
    for (r1, o1), (r2, o2) in d['safe_keys']:
        a = key2idx.get((tuple(r1), int(o1))); b = key2idx.get((tuple(r2), int(o2)))
        if a is not None and b is not None:
            out.add((min(a, b), max(a, b)))
    return out


def rules(o, HX, W, safe):
    cols = set(np.ascontiguousarray(HX.T).astype(np.uint8)[q].tobytes() for q in range(HX.shape[1]))
    dpx = o['dp_x'].astype(np.uint8)
    d0 = ~dpx.any(axis=1)
    col = np.array([r.tobytes() in cols for r in dpx])
    okX = o['cat_ok'] & (o['joint_wX'].min(axis=1) <= W)
    pX = 0.75 * np.minimum(o['joint_pwX'], 0.5) + o['est_t']
    gauge = (o['gx0'] == o['G']) & (o['gx0'] >= 0)
    cls_ok = (o['jz_c0'] >= 0) & (o['jz_c0'] == o['jz_pred'])
    lightZ = o['jz_wZ'].min(axis=1) <= W
    z1g = okX & gauge & cls_ok & (o['nfin'] >= 0) & (o['nfin'] <= 1) & o['fin_single'] & lightZ
    pair = np.zeros(len(d0), bool)
    for i in np.flatnonzero(okX & gauge & cls_ok & (o['nfin'] == 2) & o['fin_single'] & lightZ):
        a, b = sorted(int(x) for x in o['fin_mech'][i][:2])
        pair[i] = (a, b) in safe
    badjx = 1 - np.nan_to_num(o['F_jx'], nan=1.0); badjz = 1 - np.nan_to_num(o['F_jz'], nan=1.0)
    estjx = pX + np.minimum(o['jx_pwZ'], 0.5); estjz = pX + np.minimum(o['jz_pwZ'], 0.5)
    jx = okX & d0 & (o['jx_wZ'].min(axis=1) <= W)
    z1p = okX & gauge & cls_ok & (o['nfin'] >= 0) & (o['nfin'] <= 1) & lightZ
    R = {'jointX': (np.where(jx, estjx, np.inf), badjx),
         'jointXG': (np.where(jx & gauge, estjx, np.inf), badjx),
         'Z1': (np.where(okX & (d0 | col) & lightZ, estjz, np.inf), badjz),
         'Z1G': (np.where(z1g, estjz, np.inf), badjz),
         'Z1P': (np.where(z1p, estjz, np.inf), badjz),
         'Z2G': (np.where(z1p | pair, estjz, np.inf), badjz)}
    co = o['cat_ok']
    cr = o['cat_res'].astype(np.int64)
    r = cr.shape[1] + 1
    single_kappa = set()
    for j in range(1, r + 1):           # kappa_j flips CAT_j (j >= 2) and CAT_{j+1} (j <= r - 1), CAT_k is column k - 2
        v = np.zeros(r - 1, np.int64)
        if j >= 2: v[j - 2] = 1
        if j <= r - 1: v[j - 1] = 1
        single_kappa.add(v.tobytes())
    sk = np.array([x.tobytes() in single_kappa for x in cr])
    nf = o['nfin'][co]
    frac = dict(cat_ok=float(co.mean()), label_fail_single_kappa=float((~co & sk).mean()),
                d0_given_catok=float(d0[co].mean()), col_given_catok=float(col[co].mean()),
                nfin_hist_catok=[int((nf == k).sum()) for k in range(-1, 6)],
                fin_single_nfin1=int((co & (o['nfin'] == 1) & o['fin_single']).sum()),
                gauge_mismatch_catok=int((co & ~gauge & (o['gx0'] >= 0)).sum()),
                gauge_mismatch_d0=int((co & d0 & ~gauge & (o['gx0'] >= 0)).sum()),
                heavyX_catok=int((co & ~(o['joint_wX'].min(axis=1) <= W)).sum()))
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
    o = acc[np.argsort(est[acc], kind='stable')][:n]
    return set(o.tolist()), set(o[bad[o] > FAIL].tolist())


def main():
    a = sys.argv[1:]
    out = a[0]
    W = float(a[a.index('--W') + 1]) if '--W' in a else 20.0
    safe_paths = {}
    if '--safe' in a:
        for kv in a[a.index('--safe') + 1].split(','):
            k, v = kv.split('='); safe_paths[k] = v
    res = {}
    skip = set()
    for i, x in enumerate(a):
        if x in ('--W', '--safe'):
            skip |= {i, i + 1}
    for i, arg in enumerate(a[1:], 1):
        if i in skip or '=' not in arg:
            continue
        label, fl = arg.split('=', 1)
        files = [f for g in fl.split(',') for f in sorted(glob.glob(g))]
        if not files:
            continue
        design, noise, p = label.split('.', 2)
        o, nt, vh, fs = load(files)
        pirs = [d for d in ('@QCAT_ROOT@/root/home/claude/work/protosim/runs/pir', '@QCAT_ROOT@/root/home/claude/work/protosim/runs/pir',
                            os.path.expanduser('~/mnt/qcat/root/home/claude/work/protosim/runs/pir')) if os.path.isdir(d)]
        HX = np.array(json.load(open('%s/%s_%s_%s.outer.json' % (pirs[0], design, noise, p)))['HX'], dtype=np.uint8)
        safe = safe_set(safe_paths.get(noise), fs)
        R, frac = rules(o, HX, W, safe)
        evp = EVP.get((design, noise, p))
        V = nt * evp + vh if evp else None
        r = dict(files=[os.path.basename(f) for f in files], N_total=nt, n_pass_ok=len(o['cat_ok']), frac=frac,
                 n_safe=len(safe), rules={}, paired={})
        for name, (est, bad) in R.items():
            pt = Point(est, bad, nt)
            acc = np.isfinite(est)
            rr = dict(n_acc=int(acc.sum()), Ymax=float(acc.sum() / nt), k_all=int((acc & (bad > FAIL)).sum()),
                      at_y={}, y_at_p={}, V_max=(V / acc.sum() if V and acc.sum() else None))
            for Y in YS:
                x = pt.at_yield(Y)
                rr['at_y'][str(Y)] = None if x is None else dict(P=x['P'], P_hi=x['P_hi'], k=x['k'], n=x['n_acc'])
            for t in PS:
                x = y_at_p(pt, t)
                rr['y_at_p'][str(t)] = None if x is None else dict(Y=x['A'], k=x['k'], n=x['n_acc'],
                                                                    V=(V / x['n_acc'] if V else None))
            r['rules'][name] = rr
        # paired comparisons against jointX on the same shots: at matched yields and over all accepted shots
        e0, b0 = R['jointX']
        for name in ('jointXG', 'Z1', 'Z1G', 'Z1P', 'Z2G'):
            e1, b1 = R[name]
            pr = {}
            ymax0 = np.isfinite(e0).sum() / nt
            for Y in sorted(set([y for y in YS if y <= ymax0] + [float('%.3g' % ymax0)])):
                A0, F0 = ids_at_yield(e0, b0, nt, Y); A1, F1 = ids_at_yield(e1, b1, nt, Y)
                if A0 is None or A1 is None:
                    continue
                g, l = len(F1 - F0), len(F0 - F1)
                pr[str(Y)] = dict(k0=len(F0), k1=len(F1), gained=g, lost=l, changed=len(A1 - A0), p=sign_p(g, l))
            acc0 = np.isfinite(e0); acc1 = np.isfinite(e1)
            f0 = acc0 & (b0 > FAIL); f1 = acc1 & (b1 > FAIL)
            pr['all'] = dict(acc0=int(acc0.sum()), acc1=int(acc1.sum()), lost_acc=int((acc0 & ~acc1).sum()),
                             k0=int(f0.sum()), k1=int(f1.sum()), gained=int((f1 & ~f0).sum()),
                             lost=int((f0 & ~f1).sum()), p=sign_p(int((f1 & ~f0).sum()), int((f0 & ~f1).sum())))
            r['paired'][name] = pr
        res[label] = r
        print('== %s: %d files, N_total %d, pass-OK %d; %s; safe pairs %d' % (label, len(files), nt, len(o['cat_ok']),
                                                                            frac, len(safe)))
        for name, rr in r['rules'].items():
            yp = rr['y_at_p']['1e-05']
            print('   %-8s acc %5d  Ymax %.5f  k_all %d  Y@P=1e-5 %s  V/acc %s' % (
                name, rr['n_acc'], rr['Ymax'], rr['k_all'],
                ('%.5f (k %d)' % (yp['Y'], yp['k'])) if yp else '-', ('%.3g' % rr['V_max']) if rr['V_max'] else '-'))
        for name, pr in r['paired'].items():
            print('   paired %s vs jointX: all %s' % (name, pr['all']))
    json.dump(res, open(out, 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
