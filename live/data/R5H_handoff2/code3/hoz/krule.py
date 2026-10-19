"""X-sector rules of the set-2 hand-off on top of agent B's joint X model (agent R5H).

The joint X model (jointdec.JointModel, sector X) holds the pass mirror, R_0 (D'_Z in the final rows), the source rounds
SRC_1..SRC_{r-1} and the cat residual rows res_j = CAT_{j+1} xor (target crossing label of interval j), j = 1..r-1.
kappa_1 (a flip of mu_1) is a res_1 + observable mechanism, kappa_j for 1 < j < r touches res_{j-1} and res_j, kappa_r
touches res_{r-1}.  A source X fault next to CZ_j touches SRC rows and one res row.

  K0  the label check of the adopted rule (all residual bits zero), X decided by the joint decoder.
  K1  K0, or a nonzero residual of weight <= 2 whose lightest explanation x0 holds at most one mechanism that touches a
      residual row, with class(x0) = predicted class.  A wrong K1 decision needs the complement of a kappa pattern,
      r - 1 cat faults (r = 6 keeps fault distance 5).
"""
import numpy as np


def cat_touch_mask(J):
    """bool per X mechanism: touches a cat residual row."""
    cr = set(int(x) for x in J.cat_rows)
    return np.array([any(int(x) in cr for x in dd) for (dd, o), p in J.hg['X'].mech], dtype=bool)


def x0_cat_features(J, X0, ctm=None):
    """per shot: number of x0 mechanisms touching a residual row (-1 without x0) and the first two of them."""
    if ctm is None:
        ctm = cat_touch_mask(J)
    S = len(X0)
    ncat = np.full(S, -1, np.int64); cm = np.full((S, 2), -1, np.int64)
    for i, x in enumerate(X0):
        if x is None:
            continue
        x = np.asarray(x, dtype=np.int64)
        t = x[ctm[x]]
        ncat[i] = len(t)
        cm[i, :min(2, len(t))] = t[:2]
    return ncat, cm


def kappa_patterns(r):
    """residual pattern (r-1 bits as a tuple) of kappa_j, j = 1..r."""
    out = {}
    for j in range(1, r + 1):
        v = [0] * (r - 1)
        if j >= 2:
            v[j - 2] = 1
        if j <= r - 1:
            v[j - 1] = 1
        out[j] = tuple(v)
    return out


def k1_mask(res, ncat, c0, pred, wX, Wcut):
    """K1 acceptance of the X sector (res: residual bits per shot)."""
    rw = res.sum(axis=1)
    k0 = (rw == 0) & (wX.min(axis=1) <= Wcut)
    k1 = (rw <= 2) & (ncat >= 0) & (ncat <= 1) & (c0 >= 0) & (c0 == pred) & (wX.min(axis=1) <= Wcut)
    return k0 | k1
