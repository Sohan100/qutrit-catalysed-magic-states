"""R4V item 3b: set-3a decoders on fresh chunks (seeds 71101-71110), all arms on the same shots:
  PROD (t60b), CAND (R2J's v4: est + est_cat), P5 (R3P's v5 est_cat5 < 0.02), P5X (P5 with the XW posterior),
  each also with A3 (quiet catalyst preparation only, attempts n_total * P(quiet)).
Paired sign tests P5X vs CAND and P5X+A3 vs CAND+A3 at Y = 0.2, 0.15, 0.1 and at Y@P cuts, Y at P = 1e-5 and 3e-6,
calibration of recovered shots per est decade (failures against summed est).
    python3 s3a_p5x.py <out.json> <stem glob> ...      (stem files: .engine.json .jsonl.q*.npz .cand.npz .rs5.npz .xw.npz)
"""
import json, os, sys, glob
import numpy as np
from scipy.stats import binom, chi2, poisson

FAIL = 1e-6; CAP5 = 0.02
YS = (0.25, 0.2, 0.15, 0.125, 0.1)
BINS = ((0, 1e-8), (1e-8, 1e-7), (1e-7, 1e-6), (1e-6, 1e-5), (1e-5, 1e-4), (1e-4, 1e-3), (1e-3, 1e-2), (1e-2, 1))


def ul(k):
    return 0.5 * chi2.ppf(0.9, 2 * (k + 1))


def sign_p(g, l):
    n = g + l
    return 1.0 if n == 0 else float(min(1.0, 2 * binom.cdf(min(g, l), n, 0.5)))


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
        out['%.4g' % Y] = dict(k0=len(F0), k1=len(F1), gained=g, lost=l, p=sign_p(g, l))
    return out


def main():
    stems = sorted(set(f[:-12] for g in sys.argv[2:] for f in glob.glob(g + '.engine.json')))
    A = {k: [] for k in ('PROD', 'CAND', 'P5', 'P5X')}
    Q = {k: [] for k in A}
    cal = {'CAND': [], 'P5': [], 'P5X': []}
    nt = nrows = nquiet = 0; used = []
    for ci, st in enumerate(stems):
        need = [st + '.cand.npz', st + '.rs5.npz', st + '.xw.npz']
        if not all(os.path.exists(f) for f in need):
            print('skip', st); continue
        z = np.load(sorted(glob.glob(st + '.jsonl.q*.npz'))[0]); c = np.load(st + '.cand.npz')
        r = np.load(st + '.rs5.npz'); x = np.load(st + '.xw.npz')
        n = int(json.load(open(st + '.engine.json'))['agg']['shots'])
        assert len(z['F']) == int(c['n_ok'])
        pe = 0.75 * z['pwX'] + z['pwZ']; pb = 1 - z['F']; pq = c['quiet_ok'].astype(bool); pid = ci * 10 ** 7 + c['idx_ok'].astype(np.int64)
        for k in A:
            A[k].append((pe, pb, pid)); Q[k].append(pq)
        if 'idx_rec' in c.files and len(c['idx_rec']):
            rid = ci * 10 ** 7 + c['idx_rec'].astype(np.int64); rq = c['quiet_rec'].astype(bool); rb = 1 - c['F']
            ej = 0.75 * c['pwX'] + c['pwZ'] + c['est_cat']
            e5c = r['est_cat5'] if 'est_cat5' in r.files else r['est_cat']
            k5 = e5c < CAP5
            e5 = 0.75 * c['pwX'] + c['pwZ'] + e5c
            ex = 0.75 * x['pwXW'] + c['pwZ'] + e5c
            A['CAND'].append((ej, rb, rid)); Q['CAND'].append(rq)
            A['P5'].append((e5[k5], rb[k5], rid[k5])); Q['P5'].append(rq[k5])
            A['P5X'].append((ex[k5], rb[k5], rid[k5])); Q['P5X'].append(rq[k5])
            cal['CAND'].append((ej, c['F'])); cal['P5'].append((e5[k5], c['F'][k5])); cal['P5X'].append((ex[k5], c['F'][k5]))
        nt += n; nrows += int(c['n_rows']); nquiet += int(c['n_quiet']); used.append(os.path.basename(st))
    pqu = nquiet / nrows
    arms = {}
    for k in A:
        s = np.concatenate([a for a, _, _ in A[k]]); b = np.clip(np.concatenate([b for _, b, _ in A[k]]), 0, None)
        i = np.concatenate([c for _, _, c in A[k]]); q = np.concatenate(Q[k])
        arms[k] = ((s, b, i), nt)
        arms[k + '+A3'] = ((s[q], b[q], i[q]), nt * pqu)
    res = dict(chunks=used, n_chunks=len(used), nt=nt, p_quiet=pqu, rows={}, tests={}, calib={})
    for k, ((s, b, i), n) in arms.items():
        res['rows'][k] = summ(s, b, n)
    for a0, a1 in (('CAND', 'P5X'), ('CAND+A3', 'P5X+A3'), ('CAND', 'P5'), ('P5', 'P5X')):
        (x0, n0), (x1, n1) = arms[a0], arms[a1]
        res['tests']['%s vs %s' % (a1, a0)] = paired(x0, x1, n0, YS)
    for k, L in cal.items():
        e = np.concatenate([a for a, _ in L]); F = np.concatenate([b for _, b in L])
        rows = []
        for lo, hi in BINS:
            m = (e > lo) & (e <= hi)
            kk = int(((1 - F[m]) > FAIL).sum()); se = float(e[m].sum())
            rows.append(dict(lo=lo, hi=hi, n=int(m.sum()), k=kk, sum_est=se, p_tail=float(poisson.sf(kk - 1, se)) if kk else 1.0))
        res['calib'][k] = rows
    json.dump(res, open(sys.argv[1], 'w'), indent=1)
    print('%d chunks, %d attempts, P(quiet) %.4f' % (len(used), nt, pqu))
    for k, r in res['rows'].items():
        print('  %-8s Ymax %.4f | %s | %s' % (k, r['Ymax'], ' | '.join('Y@%s %.4f (%d)' % (t, v['Y'], v['k']) for t, v in r['y_at_p'].items()),
                                            ' | '.join('P@%s %.1e (%d)' % (Y, v['P'], v['k']) for Y, v in r['at_y'].items())))
    for tn, t in res['tests'].items():
        print('  %s: ' % tn + ' | '.join('Y%s %d->%d (+%d -%d, p=%.2g)' % (Y, c['k0'], c['k1'], c['gained'], c['lost'], c['p']) for Y, c in t.items()))
    for k, rows in res['calib'].items():
        print('  calib %-4s ' % k + ' | '.join('(%.0e,%.0e] %d/%.2g n%d' % (x['lo'], x['hi'], x['k'], x['sum_est'], x['n']) for x in rows if x['n']))


if __name__ == '__main__':
    main()
