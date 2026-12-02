"""Catalyst readout test: o5c33 (c = 2) against o5c33_ce (c = 3), at a cut of u fault units on o5c33 and, on
o5c33_ce, at the cut that keeps the same share of its kept attempts (the review's matched-share test).

    python3 ctest.py <noise> [u]

Per p, under equal failure rates per kept attempt, k_b ~ Bin(k_a + k_b, n_b / (n_a + n_b)). We report the expected
k_b and the probability of seeing at most the observed k_b, pooled over p by convolving the per-p binomials. Both for
all failures and for F = 1/2 failures only.
"""
import os, sys
import numpy as np
from scipy.stats import binom

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ana

L = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
noise = sys.argv[1]
u = float(sys.argv[2]) if len(sys.argv) > 2 else 2.0


def pooled_cdf(parts, kobs):
    """P[sum of independent Bin(m_i, q_i) <= kobs]."""
    dist = np.array([1.0])
    for m, q in parts:
        pm = binom.pmf(np.arange(m + 1), m, q)
        dist = np.convolve(dist, pm)
    return float(dist[:kobs + 1].sum())


rows = []
for kind in ('all', 'half'):
    parts, kb_tot, exp_tot, ka_tot = [], 0, 0.0, 0
    for p in ('0.0002', '0.0005', '0.001', '0.002'):
        A = ana.load_point('%s/out/o5c33_%s_%s' % (L, noise, p))
        Bp = ana.load_point('%s/out/o5c33_ce_%s_%s' % (L, noise, p))
        if A is None or Bp is None:
            continue
        G = u * 10 * np.log10(1 / float(p))
        acc_a = A['g'] >= G
        share = acc_a.mean()
        gb = np.sort(Bp['g'])[::-1]
        nb = int(round(share * len(gb)))
        Gb = gb[nb - 1] if nb else np.inf
        acc_b = Bp['g'] >= Gb           # tie-safe: every attempt at the edge is kept
        fa = (1 - A['F'] > 1e-6) & acc_a
        fb = (1 - Bp['F'] > 1e-6) & acc_b
        if kind == 'half':
            fa &= np.abs(A['F'] - 0.5) < 1e-6
            fb &= np.abs(Bp['F'] - 0.5) < 1e-6
        na, nbk, ka, kb = int(acc_a.sum()), int(acc_b.sum()), int(fa.sum()), int(fb.sum())
        q = nbk / (na + nbk)
        parts.append((ka + kb, q))
        kb_tot += kb; ka_tot += ka; exp_tot += (ka + kb) * q
        rows.append('%s %-4s p=%s: o5c33 cut %.1f dB keeps %d (share %.3f), k %d | o5c33_ce cut %.1f dB keeps %d, k %d | '
                    'expected %.2f' % (noise, kind, p, G, na, share, ka, Gb, nbk, kb, (ka + kb) * q))
    if parts:
        rows.append('%s %-4s pooled: o5c33 k %d, o5c33_ce k %d, expected %.2f, P[<= observed] %.2g' % (
            noise, kind, ka_tot, kb_tot, exp_tot, pooled_cdf(parts, kb_tot)))
print('\n'.join(rows))
