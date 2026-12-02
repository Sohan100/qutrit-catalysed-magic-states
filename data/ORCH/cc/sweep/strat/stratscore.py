"""Fault-order (strat) estimate at one (family, p) from the per-stratum boards in sweep/hist/strat/k<K>/.
    python stratscore.py <family sd6P|siP> <p>          (run with the venv active, on a node)

P(k; p) is exact: the Poisson-binomial distribution of the number of pass faults over the circuit's noise locations,
from the engine's rate list of the circuit at p. Growth noise is sampled directly inside every stratum. No extra cut,
per attempt, arm grow:ZM+C (SF0 rows capped at 53 dB, as the boards):
    A = sum_k P(k) a_k,    P = sum_k P(k) s_k / A,
a_k the kept share and s_k the summed infidelity per attempt of stratum k. Strata that were not run add at most
P(k > K) to the numerator (every attempt failing with 1 - F = 1), which goes into P_hi only.
P_hi: each stratum at its 90% Poisson upper limit, ul(K_k) / N_k with a failure counted as 1 - F = 1, plus that
bound. The sum of per-stratum 90% limits covers more than 90%, so P_hi is conservative.
Check: A against the direct sweep's yield at the same p (hist/train), and the direct failures where it has any.
"""
import glob, json, os, subprocess, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
SW = os.path.dirname(HERE)
sys.path.insert(0, SW)
import swplan as S  # noqa: E402
from swrun import BASE, R, pir_of  # noqa: E402
sys.path.insert(0, BASE + '/root/tmp/claude-0/scratch/c25/dmc')
from dmc_lib import ul  # noqa: E402

ARM = 'grow:ZM+C'
KMAX = 20


def pk(pir):
    info = json.loads(subprocess.run([R + '/engine/protosim_r12', pir, 'info'], capture_output=True, text=True,
                                     check=True).stdout)
    poly = np.zeros(KMAX + 2); poly[0] = 1.0
    for r, n in info['rate_hist']:
        lo, hi = 1 - r, r
        for _ in range(int(n)):
            poly[1:] = poly[1:] * lo + poly[:-1] * hi
            poly[0] *= lo
    return poly[:KMAX + 1], sum(r * n for r, n in info['rate_hist'])


def totals(f):
    H = json.load(open(f))
    b = H['arms'][ARM]['bins']
    return H['n_total'], sum(x[1] for x in b), sum(x[2] for x in b), sum(x[3] for x in b)


def main():
    fam, p = sys.argv[1], sys.argv[2]
    q = S.qstr(S.q0(fam, p))
    P, lam = pk(pir_of(fam, p))
    rows = {}
    for f in glob.glob('%s/hist/strat/k*/%s_%s_q%s_SF0c53.json' % (SW, fam, p, q)):
        k = int(f.split('/hist/strat/k')[1].split('/')[0])
        rows[k] = totals(f)
    if not rows:
        sys.exit('no strat boards for %s %s' % (fam, p))
    K = max(rows)
    missing = [k for k in range(K + 1) if k not in rows]
    print('%s p=%s q0=%s  expected pass faults per attempt %.4g' % (fam, p, q, lam))
    print(' k   P(k;p)      attempts   kept share  failures  sum(1-F)/attempt  90% limit/attempt')
    A = num = hi = 0.0
    for k in sorted(rows):
        n, kept, kf, sb = rows[k]
        a, s, u = kept / n, sb / n, ul(kf) / n
        A += P[k] * a; num += P[k] * s; hi += P[k] * u
        print('%2d  %.3e  %9d   %.5f   %6d   %.3e        %.3e' % (k, P[k], n, a, kf, s, u))
    tail = 1 - P[:K + 1].sum() + sum(P[k] for k in missing)
    print('strata not run: k in %s and k > %d, weight %.3e (bounds the numerator)' % (missing or '-', K, tail))
    print('stratified, no extra cut: yield A = %.5f, P = %.3e, P_hi = %.3e' % (A, num / A, (hi + tail) / A))
    d = '%s/hist/train/%s_%s_q%s_SF0c53.json' % (SW, fam, p, q)
    if os.path.exists(d):
        n, kept, kf, sb = totals(d)
        print('direct sweep (%d attempts): yield %.5f, failures %d, P %s' % (
            n, kept / n, kf, ('%.3e' % (sb / kept)) if kf else '< %.2e (90%%)' % (ul(0) / kept)))


if __name__ == '__main__':
    main()
