"""Cheapest half-cancelled catalyst sets for a catalyst cycle pattern (counting argument used for the screening).

An error E on a boundary catalyst data qutrit (one check sees it) made just before the CC of layer s and E^-1 made
just after the CC of layer e (layers counted 1..12 over both gates) leaves Z on the k = e - s + 1 columns of that
window in half the branches. Every catalyst readout after layers s .. e-1 deviates in every branch, the tl2s rule
forgives one deviation per check, so the set needs 2 + (readouts inside - 1) faults. The decoder completes Z on k
columns to Zbar when k > 3: k = 4 costs about two column weights of score, k = 5 about four, k = 6 is Zbar itself
(F = 1/2, no score). N1 (E before gate 2, never cancelled) needs c faults, c = readouts during gate 2.

    python cadence_weights.py
"""
import itertools


def weights(pat, end=False):
    R = sorted(set([L for L in range(1, 13) if (L - 1) % 6 in pat] + [12]))
    out = {}
    for k in (4, 5, 6):
        best = 99
        for s in range(1, 13 - k + 2):
            e = s + k - 1
            inside = [L for L in R if s <= L <= e - 1]
            best = min(best, 2 + max(0, len(inside) - 1))
        out[k] = best
    c = len([L for L in R if L >= 7]) + (1 if end else 0)
    return out, c, len(R) + (1 if end else 0)


if __name__ == '__main__':
    print('pattern (0-based positions)   cat_end  cycles  c  min faults: k=4 k=5 k=6')
    for pat, end in [((0, 1, 2, 3, 4, 5), False), ((0, 1, 2, 3, 4, 5), True), ((1, 3, 5), True), ((1, 3, 5), False),
                     ((0, 2, 4, 5), False), ((0, 1, 3, 4), False), ((0, 2, 3, 4, 5), False), ((0, 1, 3, 4, 5), False),
                     ((0, 1, 2, 4, 5), False)]:
        w, c, n = weights(pat, end)
        print('%-30s %-7s %6d %2d  %d %d %d' % (pat, end, n, c, w[4], w[5], w[6]))
    best = {}
    for n in range(3, 7):
        for pat in itertools.combinations(range(6), n):
            w, c, nc = weights(pat)
            key = n
            v = (w[6], w[5], w[4])
            if key not in best or v > best[key][0]:
                best[key] = (v, pat)
    for n in sorted(best):
        print('best pattern with %d cycles per gate: %s, (k=6, k=5, k=4) = %s' % (n, best[n][1], best[n][0]))
