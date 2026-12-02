"""Reviewer: a fair version of extra72b.py's full-gap estimate. The cut is chosen on one half of the production data
and evaluated on the other half, with extra72b.py's own estimator on each half (failure side exact from failgap,
flagged shots exact, unflagged good shots from the validation sample of that half).

Two kinds of split, as follows:
  chunk splits: the 6 ways to pick 2 of the 4 chunks as the tuning half A, the other 2 as the test half B;
  shot splits: 400 random 50/50 splits of the accepted shots (validation shots split with them).
For each split we choose on A the loosest cut whose estimated P <= 1e-5 (extra72b.py's rule) and report on B the
failures kept, the estimated yield and P. A tail model is added: failures per accepted shot above a cut, fitted on
all data as a power of ten in dB, gives the cut where the expected P falls to 1e-5.

    python splithalf.py <prod dir> <out json>
"""
import glob
import itertools
import json
import os
import sys

import numpy as np

DB = 10.0 / np.log(10.0)
FAIL = 1e-6


def chunk(stem):
    z = np.load(stem + '.dec.npz')
    S = len(z['F'])
    fa = np.load(stem + '.stage1.npz')['flag'].astype(bool)
    full = np.full(S, np.nan)
    for x in ('.gap.npz', '.gapb.npz', '.failgap.npz', '.valgap.npz'):
        if os.path.exists(stem + x):
            g = np.load(stem + x)
            full[g['rows']] = g['gap'] * DB
    val = np.zeros(S, dtype=bool)
    val[np.load(stem + '.valrows.npy')] = True
    return dict(F=z['F'], fa=fa, full=full, val=val, N=int(z['n_total']))


def estimator(d, sel, Nattempt):
    """extra72b.py's estimate on the shots in sel: returns a function cut -> (k, n_keep, P, Y)."""
    inf = 1 - d['F'][sel]
    bad = inf > FAIL
    fa = d['fa'][sel]
    full = d['full'][sel]
    val = d['val'][sel]
    vs = full[val & ~bad]
    nu = int((~fa & ~bad).sum())
    nonfail_inf = float(inf[~bad].sum())

    def at(c):
        k = int((bad & (full >= c)).sum())
        nfk = int((fa & ~bad & (full >= c)).sum())
        frac = float((vs < c).mean()) if len(vs) else 0.0
        n_keep = k + nfk + nu * (1 - frac)
        P = (float(inf[bad & (full >= c)].sum()) + nonfail_inf) / max(n_keep, 1e-9)
        return k, n_keep, P, n_keep / Nattempt
    cuts = np.unique(np.r_[full[bad], full[bad] + 0.05, 0.0])
    return at, np.sort(cuts)


def choose(at, cuts):
    for c in cuts:
        k, n, P, Y = at(c)
        if P <= 1e-5:
            return c
    return np.inf


def main():
    pdir, jout = sys.argv[1], sys.argv[2]
    res = {}
    rng = np.random.default_rng(230001)
    for noise, p in (('SD6', '0.0005'), ('SD6', '0.001'), ('SI1000', '0.0005'), ('SI1000', '0.001')):
        stems = [f[:-8] for f in sorted(glob.glob(os.path.join(pdir, 'p72b.%s.%s.s*.dec.npz' % (noise, p))))]
        cs = [chunk(s) for s in stems]
        d = {k: np.concatenate([c[k] for c in cs]) for k in ('F', 'fa', 'full', 'val')}
        cid = np.concatenate([np.full(len(c['F']), i) for i, c in enumerate(cs)])
        Ns = [c['N'] for c in cs]
        Ntot = sum(Ns)
        out = dict(point='%s %s' % (noise, p))
        at_all, cuts_all = estimator(d, np.ones(len(d['F']), bool), Ntot)
        c_all = choose(at_all, cuts_all)
        out['in_sample'] = dict(cut=float(c_all), **dict(zip(('k', 'n', 'P', 'Y'), at_all(c_all))))
        rows = []
        for A in itertools.combinations(range(len(cs)), len(cs) // 2):
            B = [i for i in range(len(cs)) if i not in A]
            sa, sb = np.isin(cid, A), np.isin(cid, B)
            atA, cutsA = estimator(d, sa, sum(Ns[i] for i in A))
            atB, _ = estimator(d, sb, sum(Ns[i] for i in B))
            c = choose(atA, cutsA)
            k, n, P, Y = atB(c)
            rows.append(dict(A=list(A), cut=round(float(c), 2), kB=k, nB=round(n), PB=P, YB=round(Y, 4)))
        out['chunk_splits'] = rows
        shot = []
        for _ in range(400):
            m = rng.random(len(d['F'])) < 0.5
            atA, cutsA = estimator(d, m, Ntot / 2)
            atB, _ = estimator(d, ~m, Ntot / 2)
            c = choose(atA, cutsA)
            shot.append((c,) + atB(c))
        sh = np.array(shot, dtype=float)
        out['shot_splits'] = dict(n=len(sh), frac_kB0=float((sh[:, 1] == 0).mean()), mean_kB=float(sh[:, 1].mean()),
                                  pooled_PB=float((sh[:, 3] * sh[:, 2]).sum() / sh[:, 2].sum()),
                                  median_YB=float(np.median(sh[:, 4])), median_cut=float(np.median(sh[:, 0])),
                                  YB_q10_q90=np.percentile(sh[:, 4], [10, 90]).tolist())
        # tail model: failures per accepted shot with full gap >= c, fitted for c in [0, max] as A 10^(-c/s)
        bad = (1 - d['F']) > FAIL
        g = np.sort(d['full'][bad])
        nacc = len(d['F'])
        grid = np.arange(0, 41, 2.0)
        cnt = np.array([(g >= c).sum() for c in grid])
        ok = cnt > 0
        A_, s_ = None, None
        if ok.sum() >= 3:
            coef = np.polyfit(grid[ok], np.log10(cnt[ok] / nacc), 1)
            s_ = -1.0 / coef[0]
            A_ = 10 ** coef[1]
        tail = dict(grid=grid.tolist(), count_ge=cnt.tolist(), A=A_, s_dB_per_decade=s_)
        if A_ is not None:
            # expected P(c) = A 10^(-c/s) * nacc / n_keep(c); n_keep from the full-data estimator
            for c in np.arange(0, 101, 1.0):
                k, n, P, Y = at_all(c)
                Pm = A_ * 10 ** (-c / s_) * nacc / max(n, 1)
                if Pm <= 1e-5:
                    tail['cut_1e-5'] = float(c)
                    tail['Y_at_cut'] = float(Y)
                    tail['P_model_at_cut'] = float(Pm)
                    break
        out['tail_model'] = tail
        res[out['point']] = out
        print(json.dumps(out), flush=True)
    json.dump(res, open(jout, 'w'), indent=1)


if __name__ == '__main__':
    main()
