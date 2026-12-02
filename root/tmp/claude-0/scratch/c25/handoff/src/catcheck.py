"""Exact circuit-level check of a verified cat (agent G12).

Builds the cat preparation and verification with the protosim IR under SD6 or SI1000 (the fault locations and
Paulis are those of the noise model, the rates do not matter), converts it to stim, and appends noiseless MPP
Z_0 Z_i observables (the bit-flip pattern relative to chain position 0).  From the detector error model, every
distinct fault mechanism is a (verification syndrome, pattern) pair of cost 1.  All combinations of at most D-1
mechanisms with zero syndrome are enumerated by meet in the middle, and each pattern keeps its cheapest fault count k.

Bound.  A pattern, written with b <= 7 of the 15 target qubits flipped, puts Z on a source qubits of supp(Zbar_src)
and b target column qubits.  The r cats of one hand-off fail independently and their patterns add up.  A Z-type
output error needs, in this representative, a source logical (sum_i a_i + other faults >= d_src = |Zbar_src|) or a
target logical (sum_i b_i + other faults >= 8, matching on the 15 x 15 code).  Source parts of two cats can cancel
each other at no cost, so nothing pays for a_i in the target bound.  Hence fewer than D faults never cause a Z-type
output error if, over all multisets {k_i >= 1} with sum k_i <= D-1,
    sum_i (vA(k_i) - k_i) <= d_src - D     and     sum_i (vB(k_i) - k_i) <= 8 - D,
with vA(k), vB(k) the largest a, b among patterns of cheapest cost k (an unbounded knapsack, solved exactly).
We also count the patterns that break the per-cat rule a <= k + floor(k (d_src - D)/(D - 1)),
b <= k + floor(k (8 - D)/(D - 1)), which implies the bound (the search in catsearch/ uses it).

    python3 catcheck.py bb5 SI1000      # or shor3, bb6, SD6
"""
import os, sys, collections
import numpy as np
import stim
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from core.ir import Circuit, NoiseModel
from post.pir2stim import pir_to_stim
import hcat

def build(design, noise, p=1e-3, wait=3, tmp=None):
    d = hcat.DESIGNS[design]
    N = d['N']
    c = Circuit()
    cat = [c.qubit('cat%d' % i) for i in range(N)]
    anc = [c.qubit('v%d' % k) for k in range(len(d['checks']))]
    L = hcat.cat_length(design)
    t_ready = 1 + wait + L
    recs = hcat.emit_cat(c, design, cat, anc, 0, t_ready)
    c.op(t_ready + 1, 'I', cat)       # one idle tick after the measurement (keeps the cat live)
    for r in recs:
        c.detector([(1, r)], kind='Q', tags=('VER',))
    tmp = tmp or '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/handoff/tmp/catcheck_%s_%s.pir' % (design, noise)
    c.write(tmp, NoiseModel(noise, p, merge_1q=(noise == 'SI1000')))
    circ, tags = pir_to_stim(tmp)
    for i in range(1, N):
        circ.append('MPP', [stim.target_z(cat[0]), stim.target_combiner(), stim.target_z(cat[i])])
        circ.append('OBSERVABLE_INCLUDE', [stim.target_rec(-1)], i - 1)
    return circ, d

def mechanisms(circ):
    dem = circ.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    mech = {}
    for inst in dem.flattened():
        if inst.type != 'error':
            continue
        dm = 0; om = 0
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dm ^= 1 << t.val
            elif t.is_logical_observable_id():
                om ^= 1 << t.val
        if dm == 0 and om == 0:
            continue
        mech[(dm, om)] = 1
    return list(mech.keys())

def closure(mech, kmax):
    """dict (det, obs) -> min cost, for all XOR combinations of at most kmax mechanisms."""
    best = {(0, 0): 0}
    frontier = {(0, 0)}
    for k in range(1, kmax + 1):
        nxt = set()
        for (d0, o0) in frontier:
            for (d1, o1) in mech:
                key = (d0 ^ d1, o0 ^ o1)
                if key not in best:
                    best[key] = k
                    nxt.add(key)
        frontier = nxt
    return best

def patterns_kmin(design, noise, wait=3):
    """dict pattern -> cheapest number of faults, over all zero-syndrome combinations of at most D-1 mechanisms."""
    circ, d = build(design, noise, wait=wait)
    t = d.get('D', d['t'] + 1) - 1
    mech = mechanisms(circ)
    ka = (t + 1) // 2; kb = t - ka
    A = closure(mech, ka)
    byA = collections.defaultdict(list)
    for (dm, om), k in A.items():
        byA[dm].append((om, k))
    best = {}; ncomb = 0
    for dm, la in byA.items():
        lb = [(o, k) for o, k in la if k <= kb]
        if not lb:
            continue
        oa = np.array([o for o, _ in la], dtype=np.int64); ca = np.array([k for _, k in la])
        ob = np.array([o for o, _ in lb], dtype=np.int64); cb = np.array([k for _, k in lb])
        X = (oa[:, None] ^ ob[None, :]).ravel(); K = (ca[:, None] + cb[None, :]).ravel()
        ok = K <= t
        ncomb += int(ok.sum())
        ok &= X != 0
        for x, k in zip(X[ok].tolist(), K[ok].tolist()):
            if best.get(x, 99) > k:
                best[x] = k
    return best, d, len(mech), ncomb


def ab(x, d):
    """(a, b) of pattern x (bits i-1 for chain positions i = 1..N-1, relative to position 0), with b <= 7."""
    N = d['N']; src = set(d['src_pos']); nS = len(src); nT = N - nS
    a = sum(1 for i in range(1, N) if i in src and (x >> (i - 1)) & 1)
    b = sum(1 for i in range(1, N) if i not in src and (x >> (i - 1)) & 1)
    if b > nT // 2:
        a, b = nS - a, nT - b
    return a, b


def knap(v, kmax):
    """max of sum_i (v[k_i] - k_i) over multisets of k_i >= 1 with sum_i k_i <= kmax."""
    best = [0] * (kmax + 1)
    for c in range(1, kmax + 1):
        best[c] = best[c - 1]
        for k in range(1, c + 1):
            if k in v:
                best[c] = max(best[c], best[c - k] + v[k] - k)
    return best[kmax]


def check(design, noise, wait=3, verbose=True):
    best, d, nm, ncomb = patterns_kmin(design, noise, wait)
    D = d.get('D', d['t'] + 1); dsrc = len(d['src_pos'])
    vA = {}; vB = {}; lin = 0; ex = []
    for x, k in best.items():
        a, b = ab(x, d)
        vA[k] = max(vA.get(k, 0), a); vB[k] = max(vB.get(k, 0), b)
        if a > k + (k * (dsrc - D)) // (D - 1) or b > k + (k * (8 - D)) // (D - 1):
            lin += 1
            if len(ex) < 4:
                ex.append((k, a, b, bin(x)))
    mA = knap(vA, D - 1); mB = knap(vB, D - 1)
    ok = mA <= dsrc - D and mB <= 8 - D
    if verbose:
        print('%s %s: D=%d, %d mechanisms, %d combinations with zero syndrome and k <= %d, %d patterns; '
              'vA %s, vB %s; excess over all cats: source %d (allowed %d), target %d (allowed %d): %s; '
              'patterns off the per-cat rule %d' % (
                  design, noise, D, nm, ncomb, D - 1, len(best), dict(sorted(vA.items())), dict(sorted(vB.items())),
                  mA, dsrc - D, mB, 8 - D, 'OK' if ok else 'FAIL', lin), flush=True)
        for e in ex:
            print('   k=%d a=%d b=%d %s' % e)
    return 0 if ok else 1


if __name__ == '__main__':
    design = sys.argv[1]; noise = sys.argv[2]
    wait = int(sys.argv[3]) if len(sys.argv) > 3 else 3
    sys.exit(1 if check(design, noise, wait) else 0)
