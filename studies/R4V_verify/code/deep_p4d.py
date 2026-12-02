"""R4V items 2b and 2c: deep set-3b held-out pass arms on R2M's laptop chunks (dev18j, dev22j; production circuit B0
and rx circuit B1), all on the same shots:
  PROD  t60t (est = 0.75 pwX + pwZ)
  C'    PROD + C v3 recovered shots from R3P's catcand5 (in3, est3 = 0.75 pwX + pwZ3 + est_cat3 < 1e-2, F3)
  P4m   PROD + P4 recovered shots with Z = max(v3, v4) (in4, est = 0.75 pwX4 + max(pwZ3, pwZ4) + est_cat4 < 1e-2, F4)
  +D    D's XZ_hyb (R2M's dport.py, theta 1e-5) on the production shots with est >= theta (estD, FD)
Paired sign tests per circuit and summed over B0 and B1 at fixed Y, Y at P, calibration of recovered shots by est
decade (failures against summed est), calibration of the shots D moves below est 1e-7.
    python3 deep_p4d.py <out.json>        (QROOT = @QCAT_ROOT@ or $HOME/mnt/qcat)
"""
import json, os, sys, glob
import numpy as np
from scipy.stats import binom, chi2, poisson

Q = os.environ.get('QROOT', '@QCAT_ROOT@')
HO = Q + '/studies/R2M_deep/ho'; P4 = Q + '/studies/R4V_verify/p4'; DD = Q + '/studies/R4V_verify/dd'
FAIL = 1e-6; CAP = 1e-2
YS = (0.175, 0.15, 0.125, 0.10, 0.075)
BINS = ((0, 1e-9), (1e-9, 1e-8), (1e-8, 1e-7), (1e-7, 1e-6), (1e-6, 1e-5), (1e-5, 1e-4), (1e-4, 1e-3), (1e-3, 1e-2))


def ul(k):
    return 0.5 * chi2.ppf(0.9, 2 * (k + 1))


def sign_p(g, l):
    n = g + l
    return 1.0 if n == 0 else float(min(1.0, 2 * binom.cdf(min(g, l), n, 0.5)))


def load_chunk(stem, ci):
    p5 = P4 + '/' + stem + '.p5.npz'
    if not os.path.exists(p5):
        return None
    nt = int(json.load(open(HO + '/' + stem + '.engine.json'))['agg']['shots'])
    z = np.load(sorted(glob.glob(HO + '/' + stem + '.jsonl.q*.npz'))[0]); p = np.load(p5)
    assert len(z['F']) == int(p['n_ok'])
    ep = 0.75 * z['pwX'] + z['pwZ']; Fp = z['F'].astype(float)
    ids_p = ci * 10 ** 7 + p['idx_ok'].astype(np.int64)
    r = dict(stem=stem, nt=nt, ep=ep, Fp=Fp, ids_p=ids_p)
    ir = p['idx_rec'].astype(np.int64)
    e3 = 0.75 * p['pwX'] + p['pwZ3'] + p['est_cat3']; m3 = p['in3'].astype(bool) & (e3 < CAP)
    em = 0.75 * p['pwX4'] + np.maximum(p['pwZ3'], p['pwZ4']) + p['est_cat4']; mm = p['in4'].astype(bool) & (em < CAP)
    r['rec'] = {"C'": (e3[m3], p['F3'][m3].astype(float), ci * 10 ** 7 + ir[m3]),
                'P4m': (em[mm], p['F4'][mm].astype(float), ci * 10 ** 7 + ir[mm])}
    df = DD + '/' + stem + '.dport.npz'
    if os.path.exists(df):
        d = np.load(df)
        assert int(d['n_acc']) == len(ep)
        eD, FD = ep.copy(), Fp.copy()
        eD[d['sel']] = d['estD']; FD[d['sel']] = d['FD']
        r['D'] = (eD, FD)
        r['dsel'] = dict(e0=ep[d['sel']], F0=Fp[d['sel']], e1=d['estD'], F1=d['FD'])
    return r


def arm(ch, rec, D):
    S, F, I = [], [], []
    for r in ch:
        e, f = (r['D'] if D else (r['ep'], r['Fp']))
        S.append(e); F.append(f); I.append(r['ids_p'])
        if rec:
            a = r['rec'][rec]; S.append(a[0]); F.append(a[1]); I.append(a[2])
    return np.concatenate(S), np.clip(1 - np.concatenate(F), 0, None), np.concatenate(I)


def summ(s, b, nt):
    o = np.argsort(s, kind='stable'); bs = b[o]; cs = np.cumsum(bs); kk = np.cumsum(bs > FAIL)
    r = dict(nt=nt, n_acc=int(len(s)), Ymax=len(s) / nt, at_y={}, y_at_p={})
    for Y in YS:
        n = int(np.ceil(Y * nt - 1e-9))
        if 0 < n <= len(s):
            k = int(kk[n - 1]); r['at_y']['%g' % Y] = dict(n=n, k=k, P=float(cs[n - 1] / n), P_hi=float(ul(k) / n))
    Pm = cs / np.arange(1, len(s) + 1)
    for t in (1e-5, 3e-6, 1e-6):
        ok = np.flatnonzero(Pm <= t)
        if len(ok):
            n = ok[-1] + 1
            r['y_at_p']['%g' % t] = dict(Y=n / nt, n=int(n), k=int(kk[n - 1]), P=float(Pm[n - 1]), cut=float(s[o[n - 1]]))
    return r


def paired(a0, a1, nt, ys):
    (s0, b0, i0), (s1, b1, i1) = a0, a1
    out = {}
    for Y in ys:
        n = int(np.ceil(Y * nt - 1e-9))
        if n <= 0 or n > len(s0) or n > len(s1):
            continue
        o0 = np.argsort(s0, kind='stable')[:n]; o1 = np.argsort(s1, kind='stable')[:n]
        F0 = set(i0[o0][b0[o0] > FAIL].tolist()); F1 = set(i1[o1][b1[o1] > FAIL].tolist())
        g, l = len(F1 - F0), len(F0 - F1)
        out['%.4g' % Y] = dict(k0=len(F0), k1=len(F1), gained=g, lost=l, changed=len(set(i1[o1].tolist()) - set(i0[o0].tolist())), p=sign_p(g, l))
    return out


def calib(ch, rec):
    e = np.concatenate([r['rec'][rec][0] for r in ch]); F = np.concatenate([r['rec'][rec][1] for r in ch])
    out = []
    for lo, hi in BINS:
        m = (e > lo) & (e <= hi)
        k = int(((1 - F[m]) > FAIL).sum()); s = float(e[m].sum())
        out.append(dict(lo=lo, hi=hi, n=int(m.sum()), k=k, sum_est=s, p_tail=float(poisson.sf(k - 1, s)) if k else 1.0))
    return out


def main():
    res = {}
    for design in ('dev18j', 'dev22j'):
        R = res[design] = dict(groups={}, strata={})
        allch = []
        for B, dv in (('B0', design), ('B1', design + 'rx')):
            stems = sorted(os.path.basename(f)[:-12] for f in glob.glob(HO + '/%s.*.engine.json' % dv))
            ch = [x for x in (load_chunk(s, len(allch) + i) for i, s in enumerate(stems)) if x is not None]
            allch += ch
            if not ch:
                continue
            nt = sum(r['nt'] for r in ch)
            hasD = all('D' in r for r in ch)
            arms = {'PROD': arm(ch, None, False), "C'": arm(ch, "C'", False), 'P4m': arm(ch, 'P4m', False)}
            if hasD:
                arms.update({'PROD+D': arm(ch, None, True), "C'+D": arm(ch, "C'", True), 'P4m+D': arm(ch, 'P4m', True)})
            y0 = len(arms['PROD'][0]) / nt * 0.999
            ys = tuple(sorted(set(YS + (y0,)), reverse=True))
            g = dict(chunks=[r['stem'] for r in ch], nt=nt, hasD=hasD, rows={k: summ(a[0], a[1], nt) for k, a in arms.items()}, tests={})
            g['tests']["P4m vs C'"] = paired(arms["C'"], arms['P4m'], nt, ys)
            if hasD:
                g['tests']["P4m+D vs P4m"] = paired(arms['P4m'], arms['P4m+D'], nt, ys)
                g['tests']["C'+D vs C'"] = paired(arms["C'"], arms["C'+D"], nt, ys)
                g['tests']['PROD+D vs PROD'] = paired(arms['PROD'], arms['PROD+D'], nt, ys)
            R['groups'][B] = g
        # strata sums over B0 and B1 at the common Y list
        for tn in ("P4m vs C'", "P4m+D vs P4m", "C'+D vs C'", 'PROD+D vs PROD'):
            acc = {}
            for B, g in R['groups'].items():
                for Y, t in g['tests'].get(tn, {}).items():
                    if float(Y) not in YS:
                        continue
                    a = acc.setdefault(Y, dict(k0=0, k1=0, gained=0, lost=0, n_strata=0))
                    for k in ('k0', 'k1', 'gained', 'lost'):
                        a[k] += t[k]
                    a['n_strata'] += 1
            for a in acc.values():
                a['p'] = sign_p(a['gained'], a['lost'])
            if acc:
                R['strata'][tn] = acc
        R['calib'] = {rec: calib(allch, rec) for rec in ("C'", 'P4m')}
        dch = [r for r in allch if 'dsel' in r]
        if dch:
            e1 = np.concatenate([r['dsel']['e1'] for r in dch]); F1 = np.concatenate([r['dsel']['F1'] for r in dch])
            F0 = np.concatenate([r['dsel']['F0'] for r in dch]); e0 = np.concatenate([r['dsel']['e0'] for r in dch])
            low = e1 < 1e-7
            R['D_moved_below_1e7'] = dict(n=int(low.sum()), k=int(((1 - F1[low]) > FAIL).sum()), sum_est=float(e1[low].sum()),
                                          k_prod=int(((1 - F0[low]) > FAIL).sum()), n_chunks=len(dch))
            R['D_calib'] = []
            for lo, hi in BINS + ((1e-2, 10),):
                m = (e1 > lo) & (e1 <= hi)
                R['D_calib'].append(dict(lo=lo, hi=hi, n=int(m.sum()), k=int(((1 - F1[m]) > FAIL).sum()), sum_est=float(e1[m].sum())))
            R['D_flips'] = int(np.sum(np.abs(F1 - F0) > 1e-9))
    json.dump(res, open(sys.argv[1], 'w'), indent=1)
    for design, R in res.items():
        for B, g in R['groups'].items():
            print('== %s %s: %d chunks, %d attempts, D %s' % (design, B, len(g['chunks']), g['nt'], g['hasD']))
            for a, r in g['rows'].items():
                print('  %-7s Ymax %.4f | %s | %s' % (a, r['Ymax'], ' | '.join('Y@%s %.4f (%d)' % (t, v['Y'], v['k']) for t, v in r['y_at_p'].items()),
                                                    ' | '.join('P@%s %.1e (%d)' % (Y, v['P'], v['k']) for Y, v in r['at_y'].items())))
            for tn, t in g['tests'].items():
                print('  %s: ' % tn + ' | '.join('Y%s %d->%d (+%d -%d, p=%.2g)' % (Y, c['k0'], c['k1'], c['gained'], c['lost'], c['p']) for Y, c in t.items()))
        for tn, acc in R['strata'].items():
            print('  strata %s: ' % tn + ' | '.join('Y%s %d->%d (+%d -%d, p=%.2g)' % (Y, c['k0'], c['k1'], c['gained'], c['lost'], c['p']) for Y, c in acc.items()))
        for rec, rows in R['calib'].items():
            print('  calib %-4s ' % rec + ' | '.join('(%.0e,%.0e] %d/%.2g n%d' % (x['lo'], x['hi'], x['k'], x['sum_est'], x['n']) for x in rows if x['n']))
        if 'D_moved_below_1e7' in R:
            print('  D moved below 1e-7: %s, flips %d' % (R['D_moved_below_1e7'], R['D_flips']))


if __name__ == '__main__':
    main()
