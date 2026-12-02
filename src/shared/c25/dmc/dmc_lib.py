# Direct Monte Carlo on decoded shots: no model terms.  For a protocol point we need, per attempted shot that passed
# every check of the protocol, the decoder's estimate est (acceptance score, lower is better) and the exact output
# fidelity F after the decoder's correction (engine state + frames).  Rejected shots carry no entry.
#   P(cut) = sum_{accepted, est <= cut} (1 - F) / N_acc(cut),   A(cut) = N_acc(cut) / N_total
# 90% one-sided Poisson limits on the failure count k (shots with 1 - F > 1e-6).
import numpy as np, glob, json, re, os
from scipy.stats import chi2
FAIL_EPS = 1e-6
def ul(k, cl=0.9):
    return 0.5 * chi2.ppf(cl, 2 * (np.asarray(k) + 1))
def ll(k, cl=0.9):
    k = np.asarray(k, dtype=float)
    return np.where(k > 0, 0.5 * chi2.ppf(1 - cl, 2 * np.maximum(k, 1)), 0.0)
class Point:
    """est: acceptance scores of accepted shots (finite), bad: 1 - F, n_total: attempts."""
    def __init__(self, est, bad, n_total, meta=None):
        est = np.asarray(est, float); bad = np.clip(np.asarray(bad, float), 0, None)
        fin = np.isfinite(est)
        o = np.argsort(est[fin], kind='stable')
        self.est = est[fin][o]; self.bad = bad[fin][o]; self.n_total = int(n_total); self.meta = meta or {}
        self.cs = np.concatenate([[0.0], np.cumsum(self.bad)])
        self.ck = np.concatenate([[0], np.cumsum(self.bad > FAIL_EPS)])
    @property
    def n_acc_all(self):
        return len(self.est)
    def at_n(self, n):
        n = int(n)
        if n <= 0 or n > len(self.est):
            return None
        S = self.cs[n]; k = int(self.ck[n])
        P = S / n
        mean_bad = S / k if k else 1.0
        return dict(n_acc=n, A=n / self.n_total, P=P, k=k, S=S,
                    P_lo=float(ll(k) * mean_bad / n), P_hi=float(ul(k) * (mean_bad if k else 1.0) / n),
                    cut=float(self.est[n - 1]))
    def at_yield(self, Y):
        """tightest cut that keeps a fraction Y of all attempts (None if the protocol never reaches Y)"""
        n = int(np.ceil(Y * self.n_total - 1e-9))
        if n > len(self.est):
            return None
        return self.at_n(n)
    def all(self):
        return self.at_n(len(self.est))
    def frontier(self, npts=60):
        if not len(self.est):
            return []
        ns = np.unique(np.round(np.logspace(0, np.log10(len(self.est)), npts)).astype(int))
        return [self.at_n(n) for n in ns]
def fmt(r):
    if r is None:
        return '-'
    if r['k'] == 0:
        return 'A %.4f  P < %.2e (UL, %d acc)' % (r['A'], r['P_hi'], r['n_acc'])
    return 'A %.4f  P %.2e [%.1e, %.1e] k %d of %d' % (r['A'], r['P'], r['P_lo'], r['P_hi'], r['k'], r['n_acc'])
