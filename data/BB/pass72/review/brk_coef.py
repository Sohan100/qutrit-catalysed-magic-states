"""Reviewer: rate-weighted count of zero-syndrome single-layer control flips, and from it the coefficient A_4 of the
four-fault bracketed logical.

For each column qubit c and gate g, B = every noise location on c from the last check interaction before its layer
up to the layer, A = every location on c from the end of its layer up to the next check interaction. Every pair
(b, a) of Paulis with an X part on c is traced (2 seeds). A pair counts when it is a zero-syndrome flip of that gate:
no nonzero detector, no flipped record and lambda != 1 (lambda sees the single-gate flip). Then
S_g = sum of r_b r_a / p^2 over counted pairs, and A_4 = S_0 * S_1 (any gate-1 flip with any gate-2 flip, which the
trace tests show for same and different columns).

    python brk_coef.py <engine> <pir> <p>
"""
import os
import sys
import tempfile

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from brk import Pir, run_trace  # noqa: E402

NP = dict(QDEP1=3, QDEP2=15, HDEP2=35, QXERR=1, QZERR=1)


def rates(P):
    r = {}
    for L in P.lines:
        s = L.split()
        if s and s[0] in ('QDEP1', 'QDEP2', 'HDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR'):
            r.setdefault('lines', []).append((s[0], float(s[1])))
    return r['lines']


def xpaulis(loc):
    tick, op, nl, k, side = loc
    out = []
    if op == 'QDEP1':
        for z in (0, 1):
            out.append(('%d %d 1 %d' % (nl, k, z), 1))
    elif op == 'QXERR':
        out.append(('%d %d 1 0' % (nl, k), 1))
    elif op == 'QDEP2':
        for z in (0, 1):
            for x2 in (0, 1):
                for z2 in (0, 1):
                    e = [0, 0, 0, 0]
                    e[2 * side], e[2 * side + 1] = 1, z
                    e[2 * (1 - side)], e[2 * (1 - side) + 1] = x2, z2
                    out.append(('%d %d %d %d %d %d' % (nl, k, *e), 1))
    elif op == 'HDEP2':
        for z in (0, 1):
            for x2 in range(3):
                for z2 in range(3):
                    out.append(('%d %d 1 %d %d %d' % (nl, k, z, x2, z2), 1))
    return out


def main():
    engine, pir, p = sys.argv[1], sys.argv[2], float(sys.argv[3])
    P = Pir(pir)
    L = rates(P)
    wd = tempfile.mkdtemp(prefix='coef_', dir=os.environ.get('BRK_TMP', None))
    S = [0.0, 0.0]
    for r in sorted(P.branchq):
        c = P.branchq[r]
        for g in (0, 1):
            t0, t1, _ = P.layer_span(c, g, r)
            chk = sorted(t for (t, k, o) in P.qops.get(c, [])
                         if k in ('CXc', 'CXt', 'CZ') and o is not None and not P.is_copy(o))
            lastZ = max([t for t in chk if t < t0], default=-1)
            nextZ = min([t for t in chk if t > t1], default=10 ** 9)
            locs = P.qlocs[c]
            Bl = [x for x in locs if lastZ <= x[0] < t0]
            Al = [x for x in locs if t1 <= x[0] < nextZ]
            s = 0.0
            npair = 0
            for b in Bl:
                for fb, _ in xpaulis(b):
                    for a in Al:
                        for fa, _ in xpaulis(a):
                            ok = True
                            for sd in (11, 12):
                                res = run_trace(engine, pir, [fb, fa], sd, wd)
                                if res['ndet'] or res['nflip'] or res['lam'] == 1:
                                    ok = False
                                    break
                            if ok:
                                rb = L[b[2]][1] / NP[b[1]] / p
                                ra = L[a[2]][1] / NP[a[1]] / p
                                s += rb * ra
                                npair += 1
            S[g] += s
            print('column r=%d gate %d: B ticks %s, A ticks %s, zero-syndrome flip pairs %d, sum r_b r_a / p^2 = %.3f'
                  % (r, g, sorted(set(x[0] for x in Bl)), sorted(set(x[0] for x in Al)), npair, s), flush=True)
    print('S_gate1 = %.3f  S_gate2 = %.3f  A_4 = S_1 S_2 = %.3f  ->  A_4 p^4 = %.2e at p = %g'
          % (S[0], S[1], S[0] * S[1], S[0] * S[1] * p ** 4, p))


if __name__ == '__main__':
    main()
