"""Scoreboard of one point of the native pass (COMMON.md rules, as studies/R10A_si1000g/code/score10.py and
studies/BB/soft2/code/common.py cut_table): yield per attempt, P = mean infidelity of the kept shots from the exact F,
failures 1 - F > 1e-6, tie-safe cuts at distinct score values, 90% Poisson upper limit 2.303 / N_acc when a cut keeps
no failure, volume per output in qudit-rounds (vol72.py).

The score of a catalyst-accepted shot is its Tesseract forced gap in dB (larger = more confident).  The first stage
sends a shot to Tesseract when its cheap score says so; every other shot is credited with gap = G_op exactly (its true
gap is at least G_op on the calibration sets), so the table is valid for every cut up to G_op and never claims a cut
above it.  Two first stages, as follows:
  rule a: stage1.py alone (cheap forced gap below 40 dB or GARI not converged), the rule fixed before production;
  rule b: rule a or stage1b.py (unforced Tesseract class differs from GARI's), added after the first chunk showed a
          failure that rule a missed.
A failure that the first stage does not flag stays in every cut, so the boards measure each two-stage rule exactly.

    python score72.py <noise> <p> <G_op dB> <prod dir> <a|b>
reads <prod dir>/p72.<noise>.<p>.s*.dec.npz, .stage1.npz, .stage1b.npz, .gap.npz, .gapb.npz and .engine.json;
prints the board and writes <prod dir>/board_<rule>.<noise>.<p>.json.
"""
import glob
import json
import os
import sys

import numpy as np
from scipy.stats import chi2

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from vol72 import Volume  # noqa: E402

FAIL = 1e-6
DB = 10.0 / np.log(10.0)


def ul90(k):
    return 0.5 * chi2.ppf(0.9, 2 * (k + 1))


def load_point(noise, p, pdir, g_op, rule='b'):
    pir = os.path.join(HERE, '..', 'pir', 'p72b_%s_%s.pir' % (noise, p))
    vol = Volume(pir)
    gaps, infid, N, V = [], [], 0, 0.0
    info = dict(chunks=[], n_flag=0, n_acc=0, n_tess=0, n_fail_loose=0)
    for f in sorted(glob.glob(os.path.join(pdir, 'p72b.%s.%s.s*.dec.npz' % (noise, p)))):
        stem = f[:-8]
        z = np.load(f)
        n_total = int(z['n_total'])
        st = np.load(stem + '.stage1.npz')
        flag = st['flag'].astype(bool)
        if rule == 'b' and os.path.exists(stem + '.stage1b.npz'):
            flag = flag | np.load(stem + '.stage1b.npz')['disagree'].astype(bool)
        elif rule == 'b' and not np.isinf(float(st['threshold'])):
            raise RuntimeError('%s: rule b needs .stage1b.npz' % stem)
        g = np.full(len(z['F']), g_op, dtype=float)
        if flag.any():
            gd = np.full(len(z['F']), np.nan)
            for gf in (stem + '.gap.npz', stem + '.gapb.npz'):
                if os.path.exists(gf):
                    gz = np.load(gf)
                    gd[gz['rows']] = gz['gap'] * DB
            if np.isnan(gd[flag]).any():
                raise RuntimeError('%s: %d flagged rows without a Tesseract gap' % (stem, int(np.isnan(gd[flag]).sum())))
            # a flagged shot keeps its own gap, capped at G_op (the table is not valid above G_op)
            g[flag] = np.minimum(gd[flag], g_op)
            g[flag & ~np.isfinite(gd)] = -np.inf
        gaps.append(g)
        infid.append(1 - z['F'])
        N += n_total
        V += vol.chunk(stem + '.engine.json')['V']
        info['chunks'].append(os.path.basename(stem))
        info['n_flag'] += int(flag.sum())
        info['n_acc'] += len(z['F'])
    gaps = np.concatenate(gaps)
    infid = np.concatenate(infid)
    info['n_fail_loose'] = int((infid > FAIL).sum())
    return gaps, infid, N, V, info


def board(gaps, infid, N, V, targets=(1e-5, 3e-6, 1e-6)):
    score = -np.where(np.isnan(gaps), -np.inf, gaps)          # smaller = better
    o = np.argsort(score, kind='stable')
    s, b = score[o], infid[o]
    last = np.flatnonzero(np.r_[s[1:] != s[:-1], True])
    cn = last + 1
    ci = np.cumsum(b)[last]
    ck = np.cumsum(b > FAIL)[last]

    def row(j):
        k = int(ck[j])
        n = int(cn[j])
        return dict(Y=n / N, P=ci[j] / n, k=k, n=n, cut_dB=float(-s[last[j]]), P90=ul90(k) / n, V_out=V / n)
    out = dict(N=int(N), V=float(V), loose=row(len(cn) - 1))
    for t in targets:
        ok = np.flatnonzero(ci / cn <= t)
        out['%g' % t] = row(int(ok.max())) if len(ok) else None
    return out


def fmt(c):
    if c is None:
        return 'none'
    pv = ('%.2e' % c['P']) if c['k'] else ('< %.1e (k=0)' % c['P90'])
    return 'Y %.4f  P %s  k %d  n %d  cut %.1f dB  P90 %.1e  V/out %.0f' % (c['Y'], pv, c['k'], c['n'], c['cut_dB'],
                                                                          c['P90'], c['V_out'])


if __name__ == '__main__':
    noise, p, g_op, pdir, rule = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5]
    gaps, infid, N, V, info = load_point(noise, p, pdir, g_op, rule)
    b = board(gaps, infid, N, V)
    b.update(info=info, G_op_dB=g_op, noise=noise, p=float(p), rule=rule)
    print('%s %s rule %s: N %d, catalyst-accepted %d, flagged %d, failures at the loosest cut %d' % (
        noise, p, rule, N, info['n_acc'], info['n_flag'], info['n_fail_loose']))
    for k in ('loose', '1e-05', '3e-06', '1e-06'):
        print('  %-6s %s' % (k, fmt(b[k])))
    json.dump(b, open(os.path.join(pdir, 'board_%s.%s.%s.json' % (rule, noise, p)), 'w'), indent=1, default=float)
