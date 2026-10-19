"""Escape stage of the catalysed factory (main session): grow the output surface code to a large matchable code.

The pass leaves |omega^2>_L in an R0 x C0 rotated surface code with an ideal final round.  As for cultivation, the
end-to-end numbers combine the pass (pre-escape) with an escape stage simulated from a perfect input:

    P_e2e = P_pre(g1) + P_esc(g2),   A_e2e = A_pre(g1) * A_esc(g2).

Growth: the small patch S occupies rows 0..R0-1, columns 0..C0-1 of a D x D rotated surface code (same plaquette
convention as gadgets/outer.surface_layout).  New data qubits to the right of S (rows < R0) start in |+>, new data
qubits below S (rows >= R0) start in |0>.  Then Zbar_big = Z on column c0 (rows 0..D-1) restricts to Zbar_S and
Xbar_big = X on row 0 restricts to Xbar_S, so the logical state is kept.  The big code's checks run for ``rounds``
noisy rounds, then every data qubit is measured noiselessly.  Two experiments: basis 'Z' (S in |0>_L, observable
Zbar, X errors) and basis 'X' (S in |+>_L, observable Xbar, Z errors).

    from protocols.escape import build_escape
    path = build_escape(7, 7, 15, 5, 'Z', 'SI1000', 1e-3, 'runs/escape/e.pir')
"""
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from core.ir import Circuit, NoiseModel  # noqa: E402
from gadgets import outer as O  # noqa: E402


def _checks(R, C):
    data, plaqs = O.surface_layout(R, C)
    return data, plaqs


def build_escape(R0, C0, D, rounds, basis, noise, p, path, c0=None):
    assert R0 <= D and C0 <= D and basis in ('Z', 'X')
    if c0 is None:
        c0 = C0 // 2
    c = Circuit()
    big_data, big_plaqs = _checks(D, D)
    s_data, s_plaqs = _checks(R0, C0)
    q = {rc: c.qubit('d%d_%d' % rc) for rc in big_data}
    s_anc = [c.qubit('sa%d' % k) for k in range(len(s_plaqs))]
    b_anc = [c.qubit('ba%d' % k) for k in range(len(big_plaqs))]
    inS = lambda rc: rc[0] < R0 and rc[1] < C0
    right = lambda rc: rc[0] < R0 and rc[1] >= C0
    below = lambda rc: rc[0] >= R0
    # ---- noiseless preparation of S in |0>_L (basis Z) or |+>_L (basis X): product state + one ideal round
    t = 0
    sq = [q[rc] for rc in s_data]
    c.op(t, 'R' if basis == 'Z' else 'RX', sq, noiseless=True)
    zc = [(s_anc[k], [(kk + 1, q[(pl['i'] + a, pl['j'] + b)]) for kk, (a, b) in enumerate(O.ORDER_Z)
                      if (pl['i'] + a, pl['j'] + b) in s_data])
          for k, pl in enumerate(s_plaqs) if pl['type'] == 'Z']
    xc = [(s_anc[k], [(kk + 1, q[(pl['i'] + a, pl['j'] + b)]) for kk, (a, b) in enumerate(O.ORDER_X)
                      if (pl['i'] + a, pl['j'] + b) in s_data], None)
          for k, pl in enumerate(s_plaqs) if pl['type'] == 'X']
    zr, xr, t = O.emit_round(c, t + 1, zchecks=zc, xchecks=xc, nslots=4, noiseless=True, x_links=False)
    for tt in range(0, t):
        c.noiseless_tick(tt)
    sref = {}
    zi = xi = 0
    for k, pl in enumerate(s_plaqs):
        key = (pl['type'], tuple(sorted(pl['supp'])))
        if pl['type'] == 'Z':
            sref[key] = zr[zi]
            zi += 1
        else:
            sref[key] = xr[xi]
            xi += 1
    # ---- growth: reset new data, then noisy rounds of the big code
    newR = [q[rc] for rc in big_data if right(rc)]
    newZ = [q[rc] for rc in big_data if below(rc)]
    if newR:
        c.op(t, 'RX', newR)
    if newZ:
        c.op(t, 'R', newZ)
    zcb = [(b_anc[k], [(kk + 1, q[(pl['i'] + a, pl['j'] + b)]) for kk, (a, b) in enumerate(O.ORDER_Z)
                       if (pl['i'] + a, pl['j'] + b) in big_data])
           for k, pl in enumerate(big_plaqs) if pl['type'] == 'Z']
    xcb = [(b_anc[k], [(kk + 1, q[(pl['i'] + a, pl['j'] + b)]) for kk, (a, b) in enumerate(O.ORDER_X)
                       if (pl['i'] + a, pl['j'] + b) in big_data], None)
           for k, pl in enumerate(big_plaqs) if pl['type'] == 'X']
    zplaq = [pl for pl in big_plaqs if pl['type'] == 'Z']
    xplaq = [pl for pl in big_plaqs if pl['type'] == 'X']
    want = 'Z' if basis == 'Z' else 'X'
    plist = zplaq if want == 'Z' else xplaq
    prev = None
    ndet = 0
    for rnd in range(rounds):
        zr, xr, t = O.emit_round(c, t + (1 if rnd == 0 else 0), zchecks=zcb, xchecks=xcb, nslots=4, x_links=False)
        recs = zr if want == 'Z' else xr
        for a, pl in enumerate(plist):
            if prev is not None:
                c.detector([(1, recs[a]), (1, prev[a])], kind='Q', tags=('ESC', 'R%d' % rnd))
                ndet += 1
                continue
            supp = [tuple(x) for x in pl['supp']]
            sp = sorted(x for x in supp if inS(x))
            npart = [x for x in supp if not inS(x)]
            okN = all((below(x) if want == 'Z' else right(x)) for x in npart)
            if not okN:
                continue
            if not sp:
                c.detector([(1, recs[a])], kind='Q', tags=('ESC', 'R0'))
                ndet += 1
                continue
            key = (want, tuple(sp))
            if key in sref:
                c.detector([(1, recs[a]), (1, sref[key])], kind='Q', tags=('ESC', 'R0'))
                ndet += 1
        prev = recs
    # ---- ideal readout of all data in the experiment basis
    allq = [q[rc] for rc in sorted(big_data)]
    fr = c.op(t, 'M' if basis == 'Z' else 'MX', allq, noiseless=True)
    c.noiseless_tick(t)
    rec_of = {rc: fr[i] for i, rc in enumerate(sorted(big_data))}
    for a, pl in enumerate(plist):
        terms = [(1, rec_of[tuple(x)]) for x in pl['supp']] + [(1, prev[a])]
        c.detector(terms, kind='Q', tags=('ESC', 'FINAL'))
        ndet += 1
    if basis == 'Z':
        obs = [(1, rec_of[(r, c0)]) for r in range(D)]
    else:
        obs = [(1, rec_of[(0, cc)]) for cc in range(D)]
    c.detector(obs, kind='Q', tags=('OBS0',))
    os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
    c.write(path, NoiseModel(noise, p, merge_1q=(noise == 'SI1000')))
    return path
