"""Compare a ladder PIR at p_lo with the one at 1e-3: same structure, rates linear in p.
Also our own location count and sum of location rates / p (= sum_f r_f / p)."""
import sys, json, collections
NOISE = {'QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2'}
AR2 = {'QDEP2', 'TDEP2', 'HDEP2'}

def read(path):
    lines = []
    for l in open(path):
        f = l.split()
        if f and f[0] in NOISE:
            lines.append((f[0], float(f[1]), tuple(f[2:])))
        else:
            lines.append((None, None, tuple(f)))
    return lines

def summ(lines, p):
    nloc = 0; s = 0.0; per = collections.Counter(); cnt = collections.Counter()
    for op, r, tg in lines:
        if op is None: continue
        n = len(tg) // (2 if op in AR2 else 1)
        nloc += n
        if r > 0:
            s += n * r / p; per[op] += n * r / p; cnt[op] += n
    return nloc, s, per, cnt

lo, hi, plo, phi = sys.argv[1], sys.argv[2], float(sys.argv[3]), float(sys.argv[4])
A, B = read(lo), read(hi)
assert len(A) == len(B), (len(A), len(B))
nstruct = 0; ratios = collections.Counter()
for (oa, ra, ta), (ob, rb, tb) in zip(A, B):
    if oa != ob or ta != tb:
        nstruct += 1
        continue
    if oa is not None:
        if ra == 0 and rb == 0: ratios['zero'] += 1
        else: ratios['%.6g' % ((ra / plo) / (rb / phi))] += 1
na, sa, pa, ca = summ(A, plo); nb, sb, pb, cb = summ(B, phi)
print(json.dumps(dict(lo=lo, hi=hi, lines=len(A), struct_diff_lines=nstruct, rate_ratio_hist=ratios,
                      nloc_lo=na, nloc_hi=nb, sum_r_over_p_lo=sa, sum_r_over_p_hi=sb,
                      by_op_lo={k: round(v, 4) for k, v in pa.items()}, by_op_hi={k: round(v, 4) for k, v in pb.items()},
                      nloc_by_op=dict(ca))))
