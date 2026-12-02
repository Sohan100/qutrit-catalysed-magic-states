"""Shared pieces of the soft-decoder test (data/BB/soft2): paths, chunk loading with the set-2 catalyst rules,
per-sector decoding problems of the pass, fidelity, tie-safe yield cuts.

Decoding problem of a sector s (X: Z-type detectors and Zbar, Z: X-type detectors and Xbar).  We take the merged
mechanisms of post/hypergap.py on the stim mirror that post/softbb.py builds for production (same mirror arguments,
lambda as a virtual qubit with prior q in the X sector, non-PS flag detectors dropped):

    H (nd x ne) detector rows, L (ne,) observable row, p (ne,) priors.

The plug-in interface of every decoder is

    decode(dem_matrix, priors, syndromes) -> (predictions, soft_scores)

with dem_matrix = vstack([H, L]) (the LAST row is the observable), priors (ne,), syndromes (S, nd) uint8,
predictions (S,) uint8 observable flips and soft_scores (S,) float, larger = more confident (dB).
"""
import json
import math
import os
import sys
import time

import numpy as np

BASE = '@QCAT_ROOT@'
PROTOSIM = BASE + '/root/home/claude/work/protosim'
SOFT2 = BASE + '/data/BB/soft2'
OUT = SOFT2 + '/out'
if PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)

# lambda prior q of the production decode (root/tmp/claude-0/scratch/c25/handoff/src/hredecode.py, Q_OF_P)
Q_OF_P = {1e-5: 2.5e-8, 3e-5: 7.5e-8, 1e-4: 2.5e-7, 3e-4: 7.5e-7, 5e-4: 1.25e-6, 1e-3: 5e-6, 2e-3: 2e-5}


def q_for(p):
    for k, v in Q_OF_P.items():
        if abs(k - p) < 1e-9 * k:
            return v
    raise KeyError(p)


def pir_path(name, noise, p):
    return '%s/runs/pir/%s_%s_%s.pir' % (PROTOSIM, name, noise, _pstr(p))


def _pstr(p):
    # file names use 0.0001, 0.0005, 0.001
    s = ('%.6f' % p).rstrip('0')
    return s


def chunk_tag(name, noise, p, seed):
    return '%s.%s.%s.s%d' % (name, noise, _pstr(p), seed)


def n_total(tag):
    return int(json.load(open('%s/%s.engine.json' % (OUT, tag)))['agg']['shots'])


class Pass:
    """The set-2 pass of one PIR: SoftBB (catalyst rules, mirrors, HyperGap problems)."""

    def __init__(self, pir, lam_q):
        from post.softbb import SoftBB
        self.pir = pir
        self.lam_q = lam_q
        self.A = SoftBB(pir, lam_soft=lam_q)
        self.prob = {}
        for s in 'XZ':
            hg = self.A.dec[s]
            self.prob[s] = dict(H=hg.Hb.tocsr(), L=hg.L.astype(np.uint8), p=hg.p.copy(), w=hg.w.copy(), hg=hg)

    def dem_matrix(self, s):
        from scipy.sparse import vstack, csr_matrix
        pr = self.prob[s]
        return vstack([pr['H'], csr_matrix(pr['L'].reshape(1, -1))]).tocsr().astype(np.uint8)

    def load(self, jsonl):
        """rows of a chunk with the production acceptance (sh['ok']) and the reasons of rejection."""
        A = self.A
        sh = A.load(jsonl)
        D = sh['D']
        ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
        sh['ps_fired'] = D[:, ps].any(axis=1)
        sh['tl2'] = A.cser.accept_matrix2(D)
        return sh

    def syndromes(self, s, D):
        A = self.A
        return A.syndromes(s, D)[:, A.dec[s].keep].astype(np.uint8)

    def obs_frame(self, sh, idx):
        a0 = sh['fx'][idx][:, self.A.zbar_pos].sum(axis=1) % 2
        b0 = sh['fz'][idx][:, self.A.xbar_pos].sum(axis=1) % 2
        return a0.astype(np.uint8), b0.astype(np.uint8)


def fidelity(psi, a, b):
    from post.decoders import fidelity as f
    return f(psi, a, b)


def qgap(g_db):
    """per-sector failure estimate from a gap in dB, q(g) = 1/(1 + 10^(g/10))."""
    g = np.asarray(g_db, dtype=float)
    return 1.0 / (1.0 + np.power(10.0, np.minimum(g, 3000.0) / 10.0))


def est_from_gaps(gX, gZ):
    """acceptance score of the hand-off study, 0.75 q(gX) + q(gZ) (an Xbar error leaves 1 - F = 3/4)."""
    return 0.75 * qgap(gX) + qgap(gZ)


def est_of(name, gX, gZ):
    """acceptance score of decoder `name` from its per-sector soft outputs: the logical-gap estimate, or for the
    cluster-statistics decoders (soft = -norm) the sum of the two sectors' cluster norms."""
    if name.startswith('clu'):
        return -(np.asarray(gX, dtype=float) + np.asarray(gZ, dtype=float))
    return est_from_gaps(gX, gZ)


# ------------------------------------------------------------------------------------------------- scoring
FAIL = 1e-6


def ul90(k):
    from scipy.stats import chi2
    return 0.5 * chi2.ppf(0.9, 2 * (k + 1))


def cut_table(score, infid, N, targets=(1e-5, 3e-6, 1e-6)):
    """Tie-safe cuts as in data/R10A_si1000g/code/score10.py: shots sorted by score (smaller = better), cuts only
    between distinct score values, P = mean infidelity of the kept shots, yield = kept / N.  score = +inf means
    rejected.  Returns dict with the loosest cut and the cut at each target P (largest yield with P <= target)."""
    score = np.asarray(score, dtype=float)
    infid = np.asarray(infid, dtype=float)
    fin = np.isfinite(score)
    s, b = score[fin], infid[fin]
    o = np.argsort(s, kind='stable')
    s, b = s[o], b[o]
    out = {'N': int(N)}
    if len(s) == 0:
        out['loose'] = dict(Y=0.0, P=float('nan'), k=0, n=0, cut=None)
        for t in targets:
            out[t] = None
        return out
    # bin edges: last index of each distinct value
    last = np.flatnonzero(np.r_[s[1:] != s[:-1], True])
    cn = last + 1
    ci = np.cumsum(b)[last]
    ck = np.cumsum(b > FAIL)[last]
    out['loose'] = dict(Y=cn[-1] / N, P=ci[-1] / cn[-1], k=int(ck[-1]), n=int(cn[-1]), cut=float(s[-1]),
                        P90=ul90(int(ck[-1])) / cn[-1])
    for t in targets:
        ok = np.flatnonzero(ci / cn <= t)
        if len(ok) == 0:
            out[t] = None
            continue
        j = ok.max()
        out[t] = dict(Y=cn[j] / N, P=ci[j] / cn[j], k=int(ck[j]), n=int(cn[j]), cut=float(s[last[j]]),
                      P90=ul90(int(ck[j])) / cn[j])
    return out


def fmt_cut(c):
    if c is None:
        return 'none'
    return 'Y %.4f P %.2e k %d (n %d, P90 %.1e)' % (c['Y'], c['P'], c['k'], c['n'], c['P90'])
