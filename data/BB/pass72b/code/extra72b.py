"""Extra production numbers for REPORT.md, beside the boards of score72.py, as follows:

1. best: the lowest P any cut of a board reaches (rules a and b), with its cut, yield and failures kept.
2. misses: every GARI failure a first-stage rule leaves unflagged, with its full gap (failgap72.sh) and cheap gap.
3. fullgap: an ESTIMATE, not a board, of what a score with the full Tesseract gap on every shot would give.  The
   failure side is exact, since failgap72.sh computed the full gap of every shot GARI gets wrong.  The yield side is
   exact for flagged shots and estimated for the rest from the validation sample of stage72.sh (30 unflagged shots
   per chunk): kept = flagged shots with gap >= cut + unflagged shots * (1 - fraction of the sample below the cut).
   We report the loosest cut with estimated P <= 1e-5 and the yield range from the sample's 90% interval.

    python extra72b.py            (writes out/prod/extra.json and prints markdown rows)
"""
import glob
import json
import os
import sys

import numpy as np
from scipy.stats import beta

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from score72 import load_point, FAIL, DB, ul90  # noqa: E402

D = os.path.normpath(os.path.join(HERE, '..', 'out', 'prod'))
POINTS = [('SD6', '0.0005'), ('SD6', '0.001'), ('SI1000', '0.0005'), ('SI1000', '0.001')]


def best_cut(gaps, infid, N):
    score = -np.where(np.isnan(gaps), -np.inf, gaps)
    o = np.argsort(score, kind='stable')
    s, b = score[o], infid[o]
    last = np.flatnonzero(np.r_[s[1:] != s[:-1], True])
    cn = last + 1
    ci = np.cumsum(b)[last]
    ck = np.cumsum(b > FAIL)[last]
    P = ci / cn
    j = int(np.flatnonzero(P == P.min()).max())
    return dict(P=float(P[j]), k=int(ck[j]), n=int(cn[j]), Y=float(cn[j] / N), cut_dB=float(-s[last[j]]),
                P90=float(ul90(int(ck[j])) / cn[j]))


def chunk_data(stem):
    z = np.load(stem + '.dec.npz')
    s = np.load(stem + '.stage1.npz')
    fa = s['flag'].astype(bool)
    fb = fa | np.load(stem + '.stage1b.npz')['disagree'].astype(bool)
    g1 = np.full(len(fa), np.nan)
    g1[s['rows']] = s['g1']
    full = np.full(len(fa), np.nan)
    for x in ('.gap.npz', '.gapb.npz', '.failgap.npz', '.valgap.npz'):
        if os.path.exists(stem + x):
            g = np.load(stem + x)
            full[g['rows']] = g['gap'] * DB
    val = np.zeros(len(fa), dtype=bool)
    val[np.load(stem + '.valrows.npy')] = True
    return dict(F=z['F'], fa=fa, fb=fb, g1=g1, full=full, val=val, N=int(z['n_total']))


def point(noise, p):
    stems = [f[:-8] for f in sorted(glob.glob(os.path.join(D, 'p72b.%s.%s.s*.dec.npz' % (noise, p))))]
    cs = [chunk_data(st) for st in stems]
    F = np.concatenate([c['F'] for c in cs])
    fa = np.concatenate([c['fa'] for c in cs])
    fb = np.concatenate([c['fb'] for c in cs])
    g1 = np.concatenate([c['g1'] for c in cs])
    full = np.concatenate([c['full'] for c in cs])
    val = np.concatenate([c['val'] for c in cs])
    N = sum(c['N'] for c in cs)
    inf = 1 - F
    bad = inf > FAIL
    out = dict(N=N, acc=len(F), fails=int(bad.sum()), F_fail=np.round(np.sort(F[bad]), 3).tolist())
    out['F_fail_counts'] = {str(k): int(v) for k, v in zip(*np.unique(np.round(F[bad], 2), return_counts=True))}
    for rule, fl in (('a', fa), ('b', fb)):
        gaps, infid, NN, V, info = load_point(noise, p, D, 30.0, rule)
        out['best_' + rule] = best_cut(gaps, infid, NN)
        m = bad & ~fl
        out['misses_' + rule] = [dict(full=round(float(a), 1), cheap=round(float(b), 1), F=round(float(c), 3))
                                 for a, b, c in zip(full[m], g1[m], F[m])]
        out['flagged_' + rule] = int(fl.sum())
    # full-gap estimate (rule a sets: the validation sample is drawn from the shots rule a leaves unflagged)
    assert not np.isnan(full[bad]).any() and not np.isnan(full[fa]).any()
    good_unfl = ~fa & ~bad
    vs = full[val & ~bad]
    nonfail_inf = float(inf[~bad].sum())
    cuts = np.unique(np.r_[full[bad], full[bad] + 0.05, 0.0, 10.0, 20.0, 30.0])
    best = None
    for c in sorted(cuts):
        keep_fail = bad & (full >= c)
        k = int(keep_fail.sum())
        nflag_keep = int((fa & ~bad & (full >= c)).sum())
        m = int((vs < c).sum())
        nv = len(vs)
        frac = m / nv
        lo_frac = beta.ppf(0.05, m, nv - m + 1) if m else 0.0
        hi_frac = beta.ppf(0.95, m + 1, nv - m)
        nu = int(good_unfl.sum())
        n_keep = k + nflag_keep + nu * (1 - frac)
        P = max(0.0, float(inf[keep_fail].sum()) + nonfail_inf) / n_keep
        row = dict(cut_dB=round(float(c), 2), k=k, P=P, Y=n_keep / N, Y_lo=(k + nflag_keep + nu * (1 - hi_frac)) / N,
                   Y_hi=(k + nflag_keep + nu * (1 - lo_frac)) / N, val_below=m, val_n=nv,
                   P90=ul90(k) / n_keep if k == 0 else None)
        if P <= 1e-5 and best is None:
            best = row
    out['fullgap_1e-5'] = best
    out['val_full_gap_quantiles_dB'] = np.round(np.percentile(vs, [0, 5, 50]), 1).tolist()
    return out


def main():
    res = {}
    for noise, p in POINTS:
        stems = glob.glob(os.path.join(D, 'p72b.%s.%s.s*.dec.npz' % (noise, p)))
        if not stems or not all(os.path.exists(s[:-8] + '.failgap.npz') for s in stems):
            print('%s %s: not complete' % (noise, p))
            continue
        r = point(noise, p)
        res['%s %s' % (noise, p)] = r
        print('%s %s: N %d, accepted %d, GARI failures %d, F of failures %s' % (
            noise, p, r['N'], r['acc'], r['fails'], r['F_fail_counts']))
        for rule in ('a', 'b'):
            b = r['best_' + rule]
            print('  rule %s: flagged %d, best P %.2e (k %d, cut %.1f dB, Y %.4f), misses %d: %s' % (
                rule, r['flagged_' + rule], b['P'], b['k'], b['cut_dB'], b['Y'], len(r['misses_' + rule]),
                r['misses_' + rule]))
        print('  full-gap estimate at P <= 1e-5: %s' % r['fullgap_1e-5'])
        print('  validation full gaps min, 5%%, median: %s' % r['val_full_gap_quantiles_dB'])
    json.dump(res, open(os.path.join(D, 'extra.json'), 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
