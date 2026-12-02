"""R11Y scoreboard helpers (score10 rules: per-attempt yield, cuts at bin edges (tie-safe), failures 1 - F > 1e-6,
P = mean infidelity of the kept shots, 90% Poisson upper limits as dmc_lib, V/out in qudit-rounds)."""
import json, glob, os, sys
import numpy as np
from scipy.stats import chi2, binom
sys.path.insert(0, '@QCAT_ROOT@/studies/R11Y_yield/code/stack10')
W = 0.02
GROWTH_QR11 = 2285.909090909091 * (2 * 11 * 11 - 1) / 449.0
ul = lambda kk: 0.5 * chi2.ppf(0.9, 2 * (kk + 1))


def add_shots(bins, score, bad, logscale):
    """add shots (score lower = better; pass arms: est, binned in log10) to a bins dict {bin: [n, k, sum_inf]}"""
    score = np.asarray(score, float); bad = np.clip(np.asarray(bad, float), 0, None)
    fin = np.isfinite(score)
    x = np.log10(np.maximum(score[fin], 1e-300)) if logscale else score[fin]
    idx = np.floor(x / W).astype(np.int64)
    for b, v in zip(idx, bad[fin]):
        e = bins.setdefault(int(b), [0, 0, 0.0]); e[0] += 1; e[1] += int(v > 1e-6); e[2] += float(v)
    return bins


def bins_of(hist, arm):
    out = {}
    for b, n, k, inf in hist['arms'][arm]['bins']:
        e = out.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += inf
    return out


def curve(bins):
    ks = sorted(bins)
    n = np.array([bins[b][0] for b in ks]); k = np.array([bins[b][1] for b in ks]); inf = np.array([bins[b][2] for b in ks])
    return np.array(ks), np.cumsum(n), np.cumsum(k), np.cumsum(inf)


def table(bins, N, V, label='', Ps=(1e-5, 3e-6, 1e-6), Ys=(0.258, 0.292, 0.35, 0.40, 0.411, 0.42), out=None):
    ks, cn, ck, ci = curve(bins)
    res = dict(label=label, N=int(N), Ymax=float(cn[-1] / N), k_all=int(ck[-1]), rows={}, at={})
    s = '%s N %d Ymax %.4f |' % (label, N, cn[-1] / N)
    for P in Ps:
        ok = np.flatnonzero(ci / np.maximum(cn, 1) <= P)
        if not len(ok):
            s += ' %.0e none |' % P; continue
        j = ok.max(); Y = cn[j] / N
        res['rows'][P] = dict(Y=float(Y), k=int(ck[j]), n=int(cn[j]), P=float(ci[j] / cn[j]), P90=float(ul(ck[j]) / cn[j]),
                              Vout=(float(V / cn[j]) if V else None))
        s += ' %.0e %.4f (k%d, P90 %.1e, V/out %s) |' % (P, Y, ck[j], ul(ck[j]) / cn[j], ('%.0f' % (V / cn[j])) if V else '-')
    for y in Ys:
        i = min(np.searchsorted(cn, y * N), len(cn) - 1)
        res['at'][y] = dict(n=int(cn[i]), k=int(ck[i]), P=float(ci[i] / cn[i]), P90=float(ul(ck[i]) / cn[i]))
    print(s)
    print('   P at Y: ' + '  '.join('%.3f %.2e (k%d)' % (y, v['P'], v['k']) for y, v in res['at'].items()))
    if out is not None:
        out.append(res)
    return res


def cond_binom(k1, n1, k2, n2):
    """one-sided p that design 1 (k1 failures in n1 kept) has a failure rate >= design 2's (k2 in n2), conditional on k1+k2"""
    if k1 + k2 == 0:
        return 1.0
    return float(binom.cdf(k1, k1 + k2, n1 / (n1 + n2)))
