"""R5G_set3a analysis helpers: operating points from exact engine records (failures 1 - F > 1e-6, P = mean infidelity
of the accepted shots, 90% Poisson limits as dmc_lib), paired sign tests on shot ids, conditional binomial tests."""
import json
import os
import subprocess
import sys

import numpy as np
from scipy.stats import binom, chi2

FAIL = 1e-6
YS = (0.3, 0.25, 0.2, 0.175, 0.15, 0.125, 0.1)
PT = (1e-4, 3e-5, 1e-5, 3e-6, 1e-6)


def ul(k, cl=0.9):
    return 0.5 * chi2.ppf(cl, 2 * (np.asarray(k) + 1))


def ll(k, cl=0.9):
    k = np.asarray(k, dtype=float)
    return np.where(k > 0, 0.5 * chi2.ppf(1 - cl, 2 * np.maximum(k, 1)), 0.0)


def sign_p(g, l):
    n = g + l
    return 1.0 if n == 0 else float(min(1.0, 2 * binom.cdf(min(g, l), n, 0.5)))


def binom2(k0, n0, k1, n1):
    """two-sided conditional binomial test of k1 given k0 + k1 failures, expected share n1 / (n0 + n1)"""
    n = k0 + k1
    if n == 0:
        return 1.0
    pe = n1 / (n0 + n1)
    return float(min(1.0, 2 * min(binom.cdf(k1, n, pe), binom.sf(k1 - 1, n, pe))))


class Arm:
    """score s (lower = better), bad = 1 - F, ids (unique per shot), nt attempts (may be fractional), V total volume"""

    def __init__(self, s, bad, ids, nt, V=None, name=''):
        s = np.asarray(s, float)
        fin = np.isfinite(s)
        o = np.argsort(s[fin], kind='stable')
        self.s = s[fin][o]
        self.b = np.clip(np.asarray(bad, float)[fin][o], 0, None)
        self.ids = np.asarray(ids, np.int64)[fin][o]
        self.nt, self.V, self.name = float(nt), V, name
        self.cs = np.cumsum(self.b)
        self.kk = np.cumsum(self.b > FAIL)

    def at_n(self, n):
        n = int(n)
        if n <= 0 or n > len(self.s):
            return None
        k = int(self.kk[n - 1]); S = float(self.cs[n - 1]); mb = S / k if k else 1.0
        return dict(Y=n / self.nt, n=n, k=k, P=S / n, P_lo=float(ll(k) * mb / n), P_hi=float(ul(k) * mb / n),
                    cut=float(self.s[n - 1]), qr=(self.V / n) if self.V else None)

    def at_y(self, Y):
        return self.at_n(int(np.ceil(Y * self.nt - 1e-9)))

    def y_at_p(self, t):
        if not len(self.s):
            return None
        Pm = self.cs / np.arange(1, len(self.s) + 1)
        ok = np.flatnonzero(Pm <= t)
        return self.at_n(ok[-1] + 1) if len(ok) else None

    def fail_ids(self, n):
        return set(self.ids[:n][self.b[:n] > FAIL].tolist())

    def summary(self):
        return dict(name=self.name, nt=self.nt, n_acc=len(self.s), Ymax=len(self.s) / self.nt if self.nt else 0,
                    k_all=int(self.kk[-1]) if len(self.s) else 0,
                    at_y={'%g' % Y: self.at_y(Y) for Y in YS if self.at_y(Y)},
                    y_at_p={'%g' % t: self.y_at_p(t) for t in PT if self.y_at_p(t)})


def paired(a0, a1, ys=YS):
    """sign test on the failures at the cut of fixed yield (same attempts normalization in both arms)"""
    out = {}
    for Y in ys:
        n0 = int(np.ceil(Y * a0.nt - 1e-9)); n1 = int(np.ceil(Y * a1.nt - 1e-9))
        if n0 <= 0 or n0 > len(a0.s) or n1 > len(a1.s):
            continue
        F0, F1 = a0.fail_ids(n0), a1.fail_ids(n1)
        g, l = len(F1 - F0), len(F0 - F1)
        out['%g' % Y] = dict(k0=len(F0), k1=len(F1), gained=g, lost=l, p=sign_p(g, l))
    return out


def unpaired(a0, a1, ys=YS):
    out = {}
    for Y in ys:
        x, y = a0.at_y(Y), a1.at_y(Y)
        if x and y:
            out['%g' % Y] = dict(k0=x['k'], n0=x['n'], k1=y['k'], n1=y['n'], p=binom2(x['k'], x['n'], y['k'], y['n']))
    return out


def vol3(pir, engs, r2j):
    try:
        v = json.loads(subprocess.run([sys.executable, os.path.join(r2j, 'vol3.py'), pir] + list(engs),
                                      capture_output=True, text=True).stdout)
        return v
    except Exception as e:  # noqa: BLE001
        print('vol3 failed', repr(e)[:200])
        return None


def fmt_tests(t):
    return ' | '.join('Y%s %d->%d (+%d -%d, p=%.2g)' % (Y, c['k0'], c['k1'], c['gained'], c['lost'], c['p']) for Y, c in t.items())


def fmt_unp(t):
    return ' | '.join('Y%s %d/%d vs %d/%d (p=%.2g)' % (Y, c['k0'], c['n0'], c['k1'], c['n1'], c['p']) for Y, c in t.items())


def fmt_arm(sm):
    y5 = sm['y_at_p'].get('1e-05'); y3 = sm['y_at_p'].get('3e-06')
    pts = ' '.join('P@%s %.1e(k%d)' % (Y, v['P'], v['k']) for Y, v in sm['at_y'].items() if Y in ('0.25', '0.2', '0.15', '0.1'))
    return 'Ymax %.4f k_all %d | Y@1e-5 %s | Y@3e-6 %s | %s' % (
        sm['Ymax'], sm['k_all'], ('%.4f (k%d)' % (y5['Y'], y5['k'])) if y5 else '-', ('%.4f (k%d)' % (y3['Y'], y3['k'])) if y3 else '-', pts)
