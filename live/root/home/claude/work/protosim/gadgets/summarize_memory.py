"""Per-round logical error from G2's memory runs (results/memory_g2sim.jsonl, results/memory_engine.jsonl).

    python3 summarize_memory.py            prints markdown tables

Per-round rate = slope of L(P) = -(2/3) ln(1 - 3P/2) between two values of R (the qutrit per-round formula of
thresh Sec. 5 linearised), which removes the R-independent offsets of the noisy preparation and final check.
Error: binomial, propagated. Runs with the same (kind, p, R, model, backend, mode, correction_tick) are pooled.
thresh references: thresh/steane/engine/steane mem1 at the same R and p (G2 ran them, numbers below).
"""
import json
import math
import os
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))

# thresh engine, same estimator: (code, model) -> {R: (shots, fail_X, fail_Z)}
THRESH = {
    ('golay_steane', 'SD6'): {10: (200000, 216, 212), 50: (200000, 1086, 1137)},
    ('qr19_steane', 'SD6'): {10: (200000, 149, 147), 50: (200000, 800, 794)},
    ('golay_steane', 'SI1000'): {5: (200000, 1240, 1249), 20: (200000, 5432, 5375)},
    ('qr19_steane', 'SI1000'): {5: (200000, 1014, 901), 20: (200000, 4347, 4178)},
}


def L(P):
    return -2.0 / 3.0 * math.log(1 - 1.5 * P)


def slope(n1, f1, R1, n2, f2, R2):
    P1, P2 = f1 / n1, f2 / n2
    s1 = math.sqrt(max(f1, 1)) / n1 / (1 - 1.5 * P1)
    s2 = math.sqrt(max(f2, 1)) / n2 / (1 - 1.5 * P2)
    return (L(P2) - L(P1)) / (R2 - R1), math.sqrt(s1 ** 2 + s2 ** 2) / (R2 - R1)


def load(path):
    rows = []
    if os.path.exists(path):
        for line in open(path):
            rows.append(json.loads(line))
    return rows


def pooled(rows, keyf):
    agg = defaultdict(lambda: dict(shots=0, fail_X=0, fail_Z=0, accepted=0, fail_X_acc=0, fail_Z_acc=0, runs=0))
    for r in rows:
        a = agg[keyf(r)]
        a['runs'] += 1
        for k in ('shots', 'fail_X', 'fail_Z', 'accepted', 'fail_X_acc', 'fail_Z_acc'):
            a[k] += int(r.get(k, 0) or 0)
    return agg


def fmt(v, e):
    return '%.2f +- %.2f' % (v, e)


def main():
    g = load(os.path.join(HERE, 'results', 'memory_g2sim.jsonl'))
    e = load(os.path.join(HERE, 'results', 'memory_engine.jsonl'))
    out = []
    for model, scale, unit in (('SD6', 1e-4, '1e-4'), ('SI1000', 1e-3, '1e-3')):
        out.append('\n%s, p = 1e-3, per-round rate in units of %s' % (model, unit))
        out.append('| kind | source | R pair | shots | eps_X | eps_Z |')
        out.append('|---|---|---|---|---|---|')
        for kind in ('golay_steane', 'qr19_steane'):
            ref = THRESH.get((kind, model))
            if ref:
                (R1, a), (R2, b) = sorted(ref.items())
                sx = slope(a[0], a[1], R1, b[0], b[1], R2)
                sz = slope(a[0], a[2], R1, b[0], b[2], R2)
                out.append('| %s | thresh engine | %d, %d | %d, %d | %s | %s |' % (
                    kind, R1, R2, a[0], b[0], fmt(sx[0] / scale, sx[1] / scale), fmt(sz[0] / scale, sz[1] / scale)))
            for label, rows, has_x in (('g2sim, G2 mock', [r for r in g if r.get('backend', 'mock') == 'mock'], True),
                                        ('g2sim, E builder', [r for r in g if r.get('backend') == 'E' and not r.get('merge_1q')], True),
                                        ('g2sim, E builder, merge_1q', [r for r in g if r.get('backend') == 'E' and r.get('merge_1q')], True),
                                        ('E engine', e, False)):
                sel = [r for r in rows if r['kind'] == kind and r.get('noise', r.get('model')) == model
                       and abs(r['p'] - 1e-3) < 1e-12 and not r.get('correction_tick') and r.get('mode', 'correct') == 'correct']
                agg = pooled(sel, lambda r: r['R'])
                Rs = sorted(agg)
                if len(Rs) < 2:
                    continue
                R1, R2 = Rs[0], Rs[-1]
                a, b = agg[R1], agg[R2]
                sz = slope(a['shots'], a['fail_Z'], R1, b['shots'], b['fail_Z'], R2)
                xs = '-'
                if has_x:
                    sx = slope(a['shots'], a['fail_X'], R1, b['shots'], b['fail_X'], R2)
                    xs = fmt(sx[0] / scale, sx[1] / scale)
                out.append('| %s | %s | %d, %d | %d, %d | %s | %s |' % (kind, label, R1, R2, a['shots'], b['shots'], xs,
                                                                      fmt(sz[0] / scale, sz[1] / scale)))
    # qsurf
    out.append('\nqsurf (SD6, correct mode, real-time lookup with the repeat condition, no correction tick), among shots '
               'that pass the post-selected preparation')
    out.append('| kind | p | source | R pair | prep acceptance | eps_X | eps_Z |')
    out.append('|---|---|---|---|---|---|---|')
    for label, rows, has_x in (('g2sim, G2 mock', [r for r in g if r.get('backend', 'mock') == 'mock'], True),
                                ('g2sim, E builder', [r for r in g if r.get('backend') == 'E'], True),
                                ('E engine', e, False)):
        sel = [r for r in rows if r['kind'].startswith('qsurf') and r.get('mode') == 'correct'
               and not r.get('correction_tick') and 'fail_Z_acc' in r]
        agg = pooled(sel, lambda r: (r['kind'], r['p'], r['R']))
        keys = sorted(set((k[0], k[1]) for k in agg))
        for kind, p in keys:
            Rs = sorted(k[2] for k in agg if k[0] == kind and k[1] == p)
            if len(Rs) < 2:
                continue
            a, b = agg[(kind, p, Rs[0])], agg[(kind, p, Rs[-1])]
            sz = slope(a['accepted'], a['fail_Z_acc'], Rs[0], b['accepted'], b['fail_Z_acc'], Rs[-1])
            xs = '-'
            if has_x:
                sx = slope(a['accepted'], a['fail_X_acc'], Rs[0], b['accepted'], b['fail_X_acc'], Rs[-1])
                xs = '%.2e +- %.1e' % sx
            acc = (a['accepted'] + b['accepted']) / (a['shots'] + b['shots'])
            out.append('| %s | %g | %s | %d, %d | %.3f | %s | %.2e +- %.1e |' % (kind, p, label, Rs[0], Rs[-1], acc, xs,
                                                                             sz[0], sz[1]))
    print('\n'.join(out))


if __name__ == '__main__':
    main()
