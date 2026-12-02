"""LADDER exact: importance sample of the general class 1 (catalyst X_L from three Pauli faults with any Z parts).

Each fault that touches Q only through catalyst Paulis has a data error D = (a, b) at its first Q contact. A triple is
a candidate if, for some signs (layers between the contacts negate a fault's whole Pauli in one branch),
    +-D_f +- D_g +- D_h = (c x_L, 0)   modulo the X-check rows (X part) and the Z-check rows (Z part), c in {1, 2},
with first contacts in [t_lo, t_hi] and within `span` ticks. We compute the total rate weight W of all candidates
without listing them, then draw `n` triples with probability proportional to their rate product.

    python3 xl2_sample.py <pir> <singles.idx.json> <out json> <t_lo> <t_hi> <span> <n> <seed> <jsonl> [<jsonl> ...]
Output: {"sets": [...], "W_all": W} for pairs_eng.py with PRESAMPLED=1.
"""
import bisect, collections, json, os, sys
import numpy as np

pir, idxp, outp = sys.argv[1:4]
t_lo, t_hi, span, nsamp, seed = (int(x) for x in sys.argv[4:9])
shots = sys.argv[9:]
idx = json.load(open(idxp))
proto = json.load(open(pir[:-4] + '.protocol.json'))
xL = proto['cat_final']['xL']
HX = proto['cat_final']['HX']
n = len(xL)
# Z checks from the PIR (QLINK_CAT Z lines, coefficient vectors)
HZ = []
for line in open(pir):
    f = line.split()
    if f and f[0] == 'QLINK_CAT' and f[2] == 'Z':
        v = [0] * n
        for x in f[3:]:
            pos, c = x.split(':')
            v[int(pos)] = int(c)
        if v not in HZ:
            HZ.append(v)


def rref(rows):
    M = [[x % 3 for x in r] for r in rows]
    piv, r = [], 0
    for c in range(n):
        i = next((i for i in range(r, len(M)) if M[i][c]), None)
        if i is None:
            continue
        M[r], M[i] = M[i], M[r]
        inv = 1 if M[r][c] == 1 else 2
        M[r] = [x * inv % 3 for x in M[r]]
        for k in range(len(M)):
            if k != r and M[k][c]:
                fct = M[k][c]
                M[k] = [(x - fct * y) % 3 for x, y in zip(M[k], M[r])]
        piv.append(c)
        r += 1
    return [(M[i], piv[i]) for i in range(r)]


BX, BZ = rref(HX), rref(HZ)


def red(v, B):
    v = [x % 3 for x in v]
    for b, p in B:
        if v[p]:
            c = v[p]
            v = [(x - c * y) % 3 for x, y in zip(v, b)]
    return tuple(v)


def key(a, b):
    return red(a, BX) + red(b, BZ)


neg = lambda k: tuple((-x) % 3 for x in k)
add = lambda u, v: tuple((x + y) % 3 for x, y in zip(u, v))
first = {}
for path in shots:
    for line in open(path):
        d = json.loads(line)
        j = d['j']
        if j in first:
            continue
        ft = d.get('ft', '').split()
        if not ft or any(e[0] in 'CR' for e in ft):
            first[j] = None
            continue
        evs = [e for e in ft if e[0] in 'FP']
        t0 = min(int(e[1:].split(':')[0]) for e in evs)
        a, b = [0] * n, [0] * n
        for e in evs:
            parts = e[1:].split(':')
            if int(parts[0]) != t0:
                continue
            if e[0] == 'F':
                for i in range(n):
                    a[i] = (a[i] + int(parts[1][i])) % 3
                    b[i] = (b[i] + int(parts[2][i])) % 3
            else:
                pos = int(parts[1])
                a[pos] = (a[pos] + int(parts[2][0])) % 3
                b[pos] = (b[pos] + int(parts[2][1])) % 3
        first[j] = (t0, key(a, b))
F = sorted([(v[0], j, v[1]) for j, v in first.items() if v and t_lo <= v[0] <= t_hi and any(v[1])])
print('Pauli faults in window', len(F), flush=True)
order = {j: i for i, (t, j, k) in enumerate(F)}
rf = {j: idx[j][5] for t, j, k in F}
loc = {j: idx[j][0] for t, j, k in F}
bykey = collections.defaultdict(list)            # key -> sorted list of (position, j)
for i, (t, j, k) in enumerate(F):
    bykey[k].append((i, j))
cum = {}
for k, L in bykey.items():
    w = np.cumsum([rf[j] for i, j in L])
    cum[k] = ([i for i, j in L], w)
TX = [tuple(c * x for x in xL) for c in (1, 2)]
targets = [key(list(t), [0] * n) for t in TX]
tick_of = [t for t, j, k in F]


def hsum(k, ilo, tmax):
    """sum of r_h over faults with key k, position > ilo and tick <= tmax"""
    if k not in cum:
        return 0.0
    pos, w = cum[k]
    a = bisect.bisect_right(pos, ilo)
    hi = bisect.bisect_right(tick_of, tmax)      # positions with tick <= tmax
    b = bisect.bisect_left(pos, hi)
    if b <= a:
        return 0.0
    return float(w[b - 1] - (w[a - 1] if a > 0 else 0.0))


pairs = []
W = 0.0
for i1, (t1, j1, k1) in enumerate(F):
    for i2 in range(i1 + 1, len(F)):
        t2, j2, k2 = F[i2]
        if t2 - t1 > span:
            break
        if loc[j2] == loc[j1]:
            continue
        need = set()
        for T in targets:
            for s2 in (k2, neg(k2)):
                r = add(T, neg(add(k1, s2)))
                need.add(r)
                need.add(neg(r))
        w3 = sum(hsum(k, i2, t1 + span) for k in need)
        if w3 > 0:
            w = rf[j1] * rf[j2] * w3
            pairs.append((i1, i2, tuple(sorted(need)), w))
            W += w
print('pairs with a completion', len(pairs), 'W_all', W, flush=True)
rng = np.random.default_rng(seed)
pw = np.array([x[3] for x in pairs])
pick = rng.choice(len(pairs), size=nsamp, p=pw / pw.sum())
sets = []
for c in pick:
    i1, i2, need, w = pairs[c]
    t1 = F[i1][0]
    cand, cw = [], []
    for k in need:
        for i, j in bykey.get(k, ()):
            if i > i2 and F[i][0] <= t1 + span and loc[j] not in (loc[F[i1][1]], loc[F[i2][1]]):
                cand.append(j)
                cw.append(rf[j])
    cw = np.array(cw)
    j3 = cand[rng.choice(len(cand), p=cw / cw.sum())]
    sets.append([F[i1][1], F[i2][1], j3])
json.dump(dict(sets=sets, W_all=W), open(outp, 'w'))
print('sampled', len(sets))
