"""Gauge-checked single-fault Z rule Z1G (agent R4H) on top of the joint Z model of agent B (jointdec.JointModel).

The destructive MX readout of the source gives Xbar_2..6 (logical qubits 2..6 of bb42 stay in |+>_L), observables
2..6 of the hand-off circuit: G = 5 bits per shot.  The joint Z decoder (pass mirror + hand-off final-slice
mechanisms) runs as production (BP+OSD x0, slice decoder, ILP when x0 is not optimal) and also returns x0.

Z1G accepts the Z sector iff
  * x0's class equals the predicted class (larger log sum),
  * the gauge flips of x0 equal G (Lg of jointdec),
  * x0 holds at most one mechanism that touches the final slice (D'_X rows), and that one lies in the final slice
    only (a hand-off fault or a final-window fault of the pass, not a measurement error of the last pass round),
  * min weight <= W (light-shot rule).
With the gauge checks the final slice has no Z-path logical of <= 5 faults, so every <= 4-fault alternative of a
single final-slice fault differs from it in (D'_X, G): accepted failures need >= 5 faults (tests: zslice_gauge.py,
val_single_z1g.py, val_pairs_z1g.py)."""
import numpy as np


def decode_x0(J, synd, s='Z', skip_w=40.0):
    """Copy of post.bbpass.BBPass.decode_sector that also returns x0 (support), its class c0 and weight w0."""
    P = J.P
    d = P.A.dec[s]
    sd = P.sd[s]
    S = synd.shape[0]
    W = np.zeros((S, 2)); Z = np.zeros((S, 2))
    X0 = [None] * S; C0 = np.full(S, -1, np.int64); W0 = np.full(S, np.inf)
    memo = {}
    for i in range(S):
        key = synd[i].tobytes()
        if key in memo:
            W[i], Z[i], X0[i], C0[i], W0[i] = memo[key]
            continue
        e = P.bp[s].decode(synd[i])
        x0 = np.flatnonzero(e)
        w0 = float(d.w[x0].sum())
        c0 = int(d.L[x0].sum() % 2)
        skipped = False
        if not d.check(synd[i], x0, c0):
            if skip_w is not None:
                w, z = P._two_runs(sd, synd[i], None, P._seed(s, synd[i], None))
                if min(w) > skip_w:
                    W[i] = w; Z[i] = z; X0[i] = None; C0[i] = -1; W0[i] = np.inf
                    memo[key] = (W[i].copy(), Z[i].copy(), None, -1, np.inf)
                    continue
            w0, x0, c0 = d.best_any(synd[i])
            if x0 is None:
                W[i] = (np.inf, np.inf); Z[i] = (-np.inf, -np.inf)
                memo[key] = (W[i].copy(), Z[i].copy(), None, -1, np.inf)
                continue
            x0 = np.asarray(x0, dtype=np.int64)
        x1 = P._seed(s, synd[i], c0)
        w, z = P._two_runs(sd, synd[i], x0, x1)
        if skip_w is not None and min(w) > skip_w:
            skipped = True
        elif w[c0] < w0 - 1e-6 or w[1 - c0] < w0 - 1e-6:
            w0b, x0b, c0b = d.best_any(synd[i])
            if x0b is not None:
                w0, x0, c0 = w0b, np.asarray(x0b, dtype=np.int64), c0b
                x1 = P._seed(s, synd[i], c0)
                w, z = P._two_runs(sd, synd[i], x0, x1)
        W[i] = w; Z[i] = z
        X0[i] = np.asarray(x0, dtype=np.int64) if not skipped else None
        C0[i] = c0 if not skipped else -1
        W0[i] = w0
        memo[key] = (w.copy(), z.copy(), X0[i], C0[i], W0[i])
    return W, Z, X0, C0, W0


def summarize(W, Z):
    zmax = np.maximum(Z[:, 0], Z[:, 1]); zmin = np.minimum(Z[:, 0], Z[:, 1])
    with np.errstate(invalid='ignore', over='ignore'):
        pw = np.exp(zmin - zmax) / (1 + np.exp(zmin - zmax))
    pw = np.where(np.isfinite(pw), pw, 0.5)
    pred = (Z[:, 1] > Z[:, 0]).astype(np.uint8)
    return pred, pw


def x0_features(J, X0):
    """per shot: gauge flips of x0 (5-bit int, -1 if no x0), number of x0 mechanisms touching the final slice and
    whether all of those lie in the final slice only."""
    S = len(X0)
    g = np.full(S, -1, np.int64); nfin = np.full(S, -1, np.int64); single = np.zeros(S, bool)
    for i, x in enumerate(X0):
        if x is None:
            continue
        x = np.asarray(x, dtype=np.int64)
        gg = 0
        for j in x:
            gg ^= int(J.Lg[j])
        g[i] = gg
        ft = J.fin_touch[x]
        nfin[i] = int(ft.sum())
        single[i] = bool(J.fin_single[x[ft]].all()) if ft.any() else True
    return g, nfin, single


def gauge_of_obs(obs):
    """5-bit int of the observed Xbar_2..6 flips (hand-off observables 2..6)."""
    obs = np.asarray(obs)
    g = np.zeros(obs.shape[0], np.int64)
    for k in range(5):
        g |= obs[:, 2 + k].astype(np.int64) << k
    return g


def z1g_mask(pred, C0, gx0, nfin, single, W, Gobs, Wcut=20.0, max_fin=1):
    return ((C0 >= 0) & (C0 == pred) & (gx0 == Gobs) & (nfin >= 0) & (nfin <= max_fin) & single
            & (W.min(axis=1) <= Wcut))
