# Paired frontier comparison, baseline (production t60t npz) vs candidate (baseline + recovered shots), direct MC.
#   python summary.py dir name noise [qtag] [cand_suffix]
import sys, os, glob, re, json
import numpy as np
from scipy.stats import chi2
FAIL = 1e-6
def ul(k): return 0.5 * chi2.ppf(0.9, 2 * (k + 1))
def ll(k): return 0.5 * chi2.ppf(0.1, 2 * k) if k > 0 else 0.0
# usage: summary.py name noise triple [triple ...]   triple = engine.json,prod.npz,cand.npz
name, noise = sys.argv[1], sys.argv[2]
VAR = os.environ.get('VARIANT', 'all')
B_est, B_bad, C_est, C_bad, C_src, nt, used = [], [], [], [], [], 0, 0
for trip in sys.argv[3:]:
    ej, pf0, cf = trip.split(',')
    pf = [pf0]
    if not (os.path.exists(ej) and os.path.exists(pf0) and os.path.exists(cf)):
        print('missing', trip); continue
    z = np.load(pf[0]); c = np.load(cf)
    n_tot = int(json.load(open(ej))['agg']['shots'])
    eb = 0.75 * z['pwX'] + z['pwZ']; bb = 1 - z['F']
    assert len(eb) == int(c['n_ok']), (pf[0], len(eb), int(c['n_ok']))
    B_est.append(eb); B_bad.append(bb)
    C_est.append(eb); C_bad.append(bb); C_src.append(np.zeros(len(eb), dtype=np.int8))
    if 'idx_rec' in c.files and len(c['idx_rec']):
        er = 0.75 * c['pwX'] + c['pwZ'] + c['est_cat']
        keep = np.ones(len(er), dtype=bool)
        if VAR == 'final':
            keep = c['tl2'].astype(bool) & ~c['syn0'].astype(bool)
        C_est.append(er[keep]); C_bad.append((1 - c['F'])[keep]); C_src.append(np.ones(int(keep.sum()), dtype=np.int8))
    nt += n_tot; used += 1
def prep(E, Bd, Sr=None):
    E = np.concatenate(E); Bd = np.clip(np.concatenate(Bd), 0, None)
    o = np.argsort(E, kind='stable')
    Sr = np.concatenate(Sr)[o] if Sr is not None else None
    return E[o], Bd[o], Sr
be, bb, _ = prep(B_est, B_bad)
ce, cb, cs = prep(C_est, C_bad, C_src)
def at_n(e, b, n):
    S = b[:n].sum(); k = int((b[:n] > FAIL).sum()); mb = S / k if k else 1.0
    return dict(n=n, A=n / nt, P=S / n, k=k, lo=ll(k) * mb / n, hi=ul(k) * mb / n, cut=e[n - 1])
print('%s %s: %d chunks, %d attempts; baseline accepted %d (%.4f), candidate %d (%.4f, +%d recovered)' % (
    name, noise, used, nt, len(be), len(be) / nt, len(ce), len(ce) / nt, int(cs.sum())))
print('Y      | baseline P [90%%]  k / n_acc                | candidate P [90%%]  k / n_acc  (recovered kept, failures)')
for Y in (0.36, 0.34, 0.33, 0.32, 0.30, 0.28, 0.27, 0.26, 0.25, 0.2, 0.15, 0.1):
    n = int(np.ceil(Y * nt - 1e-9))
    rb = at_n(be, bb, n) if n <= len(be) else None
    rc = at_n(ce, cb, n) if n <= len(ce) else None
    f = lambda r: '-' if r is None else '%.2e [%.1e,%.1e] %d/%d' % (r['P'], r['lo'], r['hi'], r['k'], r['n'])
    extra = '' if rc is None else ' (%d, %d)' % (cs[:n].sum(), ((cb[:n] > FAIL) & (cs[:n] == 1)).sum())
    print('%.2f  | %s | %s%s' % (Y, f(rb), f(rc), extra))
for target in (1e-4, 3e-5, 1e-5, 3e-6, 1e-6):
    out = []
    for e, b in ((be, bb), (ce, cb)):
        cm = np.cumsum(b) / np.arange(1, len(b) + 1)
        ok = np.flatnonzero(cm <= target)
        if len(ok) == 0:
            out.append('-'); continue
        n = ok[-1] + 1
        r = at_n(e, b, n)
        out.append('Y %.4f (k %d, n %d, P %.2e, hi %.1e)' % (r['A'], r['k'], n, r['P'], r['hi']))
    print('P<=%.0e: baseline %s | candidate %s' % (target, out[0], out[1]))
