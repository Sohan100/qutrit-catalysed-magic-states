"""R4V item 2a: D (XZ_hyb, R2I's D stage r2i_d.py, thr 1e-4, q 9e-5) against C on the dev22q laptop chunks of R2I's
cfg_final (B0 = A's s41101-15 and C's s43601-14 on the production circuit, B1 = R2I's 18 rx chunks).
Arms per chunk, as R2I's r2i_table.py: C = production (t60t, est = 0.75 pwX + pwZ) plus C's recovered shots
(est + est_cat); C+D = the same with D's decision and est_D on the production shots with est >= thr.
Paired failures gained and lost at fixed Y per circuit (B0, B1) and summed over the two strata; Y at P; calibration of
the shots D re-scores, by est_D decade, and of the shots D moves below est 1e-7.
Runs in the laptop sandbox (QROOT=$HOME/mnt/qcat) or on Windows (QROOT=@QCAT_ROOT@).
    python3 d22_ana.py <cfg_final.json> <d22 dir> <out.json>
"""
import json, os, sys, glob
import numpy as np
from scipy.stats import binom, chi2, poisson

Q = os.environ.get('QROOT', '@QCAT_ROOT@')
FAIL = 1e-6
YS = (0.30, 0.25, 0.20, 0.15, 0.10)
BINS = ((0, 1e-9), (1e-9, 1e-8), (1e-8, 1e-7), (1e-7, 1e-6), (1e-6, 1e-5), (1e-5, 1e-4), (1e-4, 1e-3), (1e-3, 1e-2), (1e-2, 10))


def P(p):
    return p.replace('\\', '/').replace('@QCAT_ROOT@', Q)


def ul(k):
    return 0.5 * chi2.ppf(0.9, 2 * (k + 1))


def ll(k):
    return 0.5 * chi2.ppf(0.1, 2 * k) if k else 0.0


def sign_p(g, l):
    n = g + l
    return 1.0 if n == 0 else float(min(1.0, 2 * binom.cdf(min(g, l), n, 0.5)))


def load(c, ddir):
    tag = P(c['tag'])
    stem = os.path.basename(tag)
    nt = int(json.load(open(tag + '.engine.json'))['agg']['shots'])
    z = np.load(sorted(glob.glob(tag + '.jsonl.q*.npz'))[0])
    est = 0.75 * z['pwX'] + z['pwZ']; bad = 1 - z['F']
    cp = P(c['cnpz']) if c.get('cnpz') else P(c.get('out', c['tag'])) + '.r2iC.npz'
    cz = np.load(cp)
    assert int(cz['n_ok']) == len(est)
    idx_ok = cz['idx_ok']
    f = os.path.join(ddir, stem + '.r2iD.npz')
    if not os.path.exists(f):
        return None
    dz = np.load(f)
    assert np.allclose(dz['F_prod'], z['F'][dz['sel']]) and np.allclose(dz['est_prod'], est[dz['sel']])
    estD, badD = est.copy(), bad.copy()
    estD[dz['sel']] = dz['est_D']; badD[dz['sel']] = 1 - dz['F_D']
    er = 0.75 * cz['pwX'] + cz['pwZ'] + cz['est_cat']; br = 1 - cz['F']
    return dict(stem=stem, nt=nt, est=est, bad=bad, estD=estD, badD=badD, ids=idx_ok, er=er, br=br, ir=cz['idx_rec'],
                sel=dz['sel'], est_sel=dz['est_prod'], F_sel=dz['F_prod'], estD_sel=dz['est_D'], FD_sel=dz['F_D'],
                flip=(dz['flipX'] | dz['flipZ']).astype(bool), nmis=int(dz['nmis']))


def arm(ch, D):
    S, B, I = [], [], []
    for ci, r in enumerate(ch):
        S += [r['estD'] if D else r['est'], r['er']]
        B += [r['badD'] if D else r['bad'], r['br']]
        I += [ci * 10 ** 7 + r['ids'], ci * 10 ** 7 + r['ir']]
    return np.concatenate(S), np.clip(np.concatenate(B), 0, None), np.concatenate(I).astype(np.int64)


def at_n(s, b, n):
    o = np.argsort(s, kind='stable')[:n]
    return o


def summ(s, b, nt):
    o = np.argsort(s, kind='stable'); bs = b[o]; cs = np.cumsum(bs); kk = np.cumsum(bs > FAIL)
    r = dict(nt=nt, n_acc=len(s), Ymax=len(s) / nt, at_y={}, y_at_p={})
    for Y in YS:
        n = int(np.ceil(Y * nt - 1e-9))
        if 0 < n <= len(s):
            k = int(kk[n - 1])
            r['at_y']['%.2f' % Y] = dict(n=n, k=k, P=float(cs[n - 1] / n), P_hi=float(ul(k) / n), cut=float(s[o[n - 1]]))
    Pm = cs / np.arange(1, len(s) + 1)
    for t in (1e-5, 3e-6):
        ok = np.flatnonzero(Pm <= t)
        if len(ok):
            n = ok[-1] + 1
            r['y_at_p']['%g' % t] = dict(Y=n / nt, n=int(n), k=int(kk[n - 1]), P=float(Pm[n - 1]), cut=float(s[o[n - 1]]))
    return r


def paired(ch, nt):
    s0, b0, i0 = arm(ch, False); s1, b1, i1 = arm(ch, True)
    out = {}
    for Y in YS:
        n = int(np.ceil(Y * nt - 1e-9))
        if n > len(s0) or n > len(s1) or n <= 0:
            continue
        o0 = at_n(s0, b0, n); o1 = at_n(s1, b1, n)
        F0 = set(i0[o0][b0[o0] > FAIL].tolist()); F1 = set(i1[o1][b1[o1] > FAIL].tolist())
        A0 = set(i0[o0].tolist()); A1 = set(i1[o1].tolist())
        g, l = len(F1 - F0), len(F0 - F1)
        out['%.2f' % Y] = dict(k0=len(F0), k1=len(F1), gained=g, lost=l, changed=len(A1 - A0), p=sign_p(g, l))
    return out


def calib(ch):
    e = np.concatenate([r['estD_sel'] for r in ch]); F = np.concatenate([r['FD_sel'] for r in ch])
    ep = np.concatenate([r['est_sel'] for r in ch]); Fp = np.concatenate([r['F_sel'] for r in ch])
    rows = []
    for lo, hi in BINS:
        m = (e > lo) & (e <= hi)
        rows.append(dict(lo=lo, hi=hi, n=int(m.sum()), k=int(((1 - F[m]) > FAIL).sum()), sum_est=float(e[m].sum()),
                         k_prod_same_shots=int(((1 - Fp[m]) > FAIL).sum())))
    low = e < 1e-7
    mv = dict(n=int(low.sum()), k=int(((1 - F[low]) > FAIL).sum()), sum_est=float(e[low].sum()),
              k_prod=int(((1 - Fp[low]) > FAIL).sum()), est_prod_min=float(ep[low].min()) if low.any() else None)
    return rows, mv


def main():
    cfg = json.load(open(P(sys.argv[1]))); ddir = P(sys.argv[2])
    d = cfg['designs']['dev22q']
    G = {'B0': d.get('B0a', []) + d.get('B0ac', []) + d.get('B0c', []), 'B1': d.get('B1', []) + d.get('B1p', [])}
    res = dict(groups={}, strata={})
    for B, cl in G.items():
        ch = [x for x in (load(c, ddir) for c in cl) if x is not None]
        nt = sum(r['nt'] for r in ch)
        s0, b0, _ = arm(ch, False); s1, b1, _ = arm(ch, True)
        rows, mv = calib(ch)
        res['groups'][B] = dict(n_chunks=len(ch), of=len(cl), nt=nt, C=summ(s0, b0, nt), CD=summ(s1, b1, nt), paired=paired(ch, nt),
                                n_sel=int(sum(len(r['sel']) for r in ch)), n_flip=int(sum(r['flip'].sum() for r in ch)),
                                nmis=int(sum(r['nmis'] for r in ch)), calib=rows, moved_below_1e7=mv)
    acc = {}
    for B, g in res['groups'].items():
        for Y, t in g['paired'].items():
            a = acc.setdefault(Y, dict(k0=0, k1=0, gained=0, lost=0, changed=0, strata=0))
            for k in ('k0', 'k1', 'gained', 'lost', 'changed'):
                a[k] += t[k]
            a['strata'] += 1
    for Y, a in acc.items():
        a['p'] = sign_p(a['gained'], a['lost'])
    res['strata'] = acc
    mv = dict(n=0, k=0, sum_est=0.0, k_prod=0)
    for g in res['groups'].values():
        for k in mv:
            mv[k] += g['moved_below_1e7'][k]
    mv['p_tail'] = float(poisson.sf(mv['k'] - 1, mv['sum_est'])) if mv['k'] else 1.0
    res['moved_below_1e7'] = mv
    json.dump(res, open(P(sys.argv[3]), 'w'), indent=1)
    for B, g in res['groups'].items():
        print('== %s: %d/%d chunks, %d attempts, D re-scored %d shots, decisions flipped %d, F re-check mismatches %d' % (
            B, g['n_chunks'], g['of'], g['nt'], g['n_sel'], g['n_flip'], g['nmis']))
        for a in ('C', 'CD'):
            r = g[a]
            print('  %-3s Ymax %.4f | %s | %s' % (a, r['Ymax'], ' | '.join('P@%s %.1e (%d)' % (Y, v['P'], v['k']) for Y, v in r['at_y'].items()),
                                                ' | '.join('Y@%s %.4f (%d)' % (t, v['Y'], v['k']) for t, v in r['y_at_p'].items())))
        print('  paired CD vs C: ' + ' | '.join('Y%s %d->%d (+%d -%d, p=%.2g, chg %d)' % (Y, t['k0'], t['k1'], t['gained'], t['lost'], t['p'], t['changed'])
                                               for Y, t in g['paired'].items()))
        print('  calibration of D-rescored shots (est_D bins): ' + ' | '.join('(%.0e,%.0e] %d/%d sum %.2g' % (x['lo'], x['hi'], x['k'], x['n'], x['sum_est'])
                                                                         for x in g['calib'] if x['n']))
        print('  moved below est 1e-7: %s' % g['moved_below_1e7'])
    print('strata B0+B1: ' + ' | '.join('Y%s %d->%d (+%d -%d, p=%.2g)' % (Y, a['k0'], a['k1'], a['gained'], a['lost'], a['p']) for Y, a in acc.items()))
    print('moved below 1e-7 total: %s' % mv)


if __name__ == '__main__':
    main()
