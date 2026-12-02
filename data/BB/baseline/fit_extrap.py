"""Fit the paper's ansatz  p_L(p) = p^(d'/2) exp(c0 + c1 p + c2 p^2)  (2308.07915, Table 1 caption) to our per-round
logical error rates and evaluate it at lower p.

  python fit_extrap.py <code> <noise> <dprime> <pmin> <pmax> [p_eval ...]
Uses results.csv rows (best decoder, Z memory, rounds = d) with at least 5 errors and pmin <= p <= pmax.
Weighted least squares on log p_L with weights = errors (Poisson relative error 1/sqrt(errors)); the interval is
the 16th-84th percentile over 2000 Poisson resamplings of the error counts.
"""
import sys
sys.dont_write_bytecode = True
import csv
import os
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))


def load(code, noise, pmin, pmax):
    rows = []
    for r in csv.DictReader(open(os.path.join(HERE, 'results.csv'))):
        if int(r['code']) != code or r['noise'] != noise or r.get('basis', 'Z') != 'Z':
            continue
        if int(r['rounds']) != {72: 6, 90: 10, 144: 12}[code]:
            continue
        p = float(r['p'])
        if pmin <= p <= pmax and int(r['errors']) >= 5:
            rows.append((p, int(r['errors']), int(r['shots']), int(r['rounds'])))
    return sorted(rows)


def fit(ps, ler, w, dp, deg):
    y = np.log(ler) - (dp / 2) * np.log(ps)
    X = np.vstack([ps ** i for i in range(deg + 1)]).T
    W = np.sqrt(w)
    c, *_ = np.linalg.lstsq(X * W[:, None], y * W, rcond=None)
    return c


def predict(c, p, dp):
    return p ** (dp / 2) * np.exp(sum(ci * p ** i for i, ci in enumerate(c)))


def main():
    code, noise, dp = int(sys.argv[1]), sys.argv[2], float(sys.argv[3])
    pmin, pmax = float(sys.argv[4]), float(sys.argv[5])
    pev = [float(x) for x in sys.argv[6:]] or [1e-3]
    rows = load(code, noise, pmin, pmax)
    ps = np.array([r[0] for r in rows])
    k = np.array([r[1] for r in rows])
    n = np.array([r[2] for r in rows])
    rr = rows[0][3]
    deg = min(2, len(rows) - 1)
    ler = 1 - (1 - k / n) ** (1 / rr)
    c = fit(ps, ler, k, dp, deg)
    rng = np.random.default_rng(0)
    boots = []
    for _ in range(2000):
        kb = rng.poisson(k)
        kb = np.maximum(kb, 1)
        lb = 1 - (1 - kb / n) ** (1 / rr)
        boots.append(fit(ps, lb, kb, dp, deg))
    print('points:', [(p, int(a), int(b)) for p, a, b in zip(ps, k, n)])
    print("fit c0..c%d = %s  (d'=%g)" % (deg, np.round(c, 3).tolist(), dp))
    for p in pev:
        v = predict(c, p, dp)
        bs = np.array([predict(b, p, dp) for b in boots])
        lo, hi = np.percentile(bs, [16, 84])
        print('p=%g: p_L per round = %.2e  [%.2e, %.2e]' % (p, v, lo, hi))


if __name__ == '__main__':
    main()
