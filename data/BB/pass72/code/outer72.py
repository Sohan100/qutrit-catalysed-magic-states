"""Outer-code gadgets for the native [[72,12,6]] pass (data/BB/pass72).

This module re-exports every name of protosim's gadgets/outer.py unchanged and adds:

  bb72_code(col=0, perm=None)   the [[72,12,6]] bivariate bicycle code of data/BB/baseline (bbcodes.BBCode(72)),
                                logical `col` of the symplectic basis in logicals_72.json as the magic-state qubit
                                (Zbar = zbar[col], the column, weight 6; Xbar = xbar[col]), and the depth-7 CNOT
                                schedule of Bravyi et al. (2308.07915, Table 5) as written in data/BB/baseline/
                                bbcircuit.py (SX, SZ).
  emit_round(...)               protosim's emit_round, except that when D7 is set and the round uses the depth-7
                                slots, the round is laid out as in bbcircuit.py:
                                  full round (nslots 7):   t0      R(Z anc) [data reset]
                                                           t0+1    RX(X anc), CX slot 1 (Z checks only)
                                                           t0+2..6 CX slots 2..6 (X and Z checks)
                                                           t0+7    CX slot 7 (X checks only), M(Z anc)
                                                           t0+8    MX(X anc)
                                  Z-only round (nslots 6): t0 R(Z anc), t0+1..6 CX, t0+7 M(Z anc)
                                The returned next tick is t0 + 8 in both cases (a following round may reset its Z
                                ancillas in the MX tick, as in the paper), t0 + 9 for a noiseless full round (so that
                                the caller's noiseless tick range covers the MX tick).
"""
import json
import os
import sys

import numpy as np

PROTOSIM = '@QCAT_ROOT@/root/home/claude/work/protosim'
BASELINE = '@QCAT_ROOT@/data/BB/baseline'
for _p in (PROTOSIM, BASELINE):
    if _p not in sys.path:
        sys.path.insert(0, _p)

from gadgets.outer import *  # noqa: F401,F403,E402
from gadgets import outer as _base  # noqa: E402

D7 = False      # set by build72 for the bb72 outer code


def bb72_code(col=0, perm=None):
    from bbcodes import BBCode
    import bbcircuit
    code = BBCode(72)
    lg = json.load(open(os.path.join(BASELINE, 'logicals_72.json')))
    HX = np.array(code.HX, dtype=np.uint8) % 2
    HZ = np.array(code.HZ, dtype=np.uint8) % 2
    assert (HX == np.array(lg['HX'], dtype=np.uint8)).all() and (HZ == np.array(lg['HZ'], dtype=np.uint8)).all()
    n = 72
    h = code.h
    column = list(lg['zbar'][col])
    if perm is not None:
        perm = [int(x) for x in perm]
        assert sorted(perm) == list(range(len(column)))
        column = [column[i] for i in perm]
    zL = np.zeros(n, dtype=np.uint8)
    zL[lg['zbar'][col]] = 1
    xL = np.zeros(n, dtype=np.uint8)
    xL[lg['xbar'][col]] = 1
    assert int(xL.astype(int) @ zL % 2) == 1
    bit_of = [-1] * n
    for r, q in enumerate(column):
        bit_of[q] = r
    xmask = [[int(HX[a, q]) for q in column] for a in range(h)]
    zcol = [[r for r, q in enumerate(column) if HZ[a, q]] for a in range(h)]
    SX, SZ = bbcircuit.SX, bbcircuit.SZ
    bbcircuit.check_schedule(code)
    # slot k = paper CNOT layer k-1 (layers 0..6); X checks use layers 1..6, Z checks layers 0..5
    schedX = [[(t + 1, int(code.x_nbr(i, SX[t]))) for t in range(7) if SX[t] is not None] for i in range(h)]
    schedZ = [[(t + 1, int(code.z_nbr(i, SZ[t]))) for t in range(7) if SZ[t] is not None] for i in range(h)]
    sched = dict(Z=schedZ, full=dict(X=schedX, Z=schedZ), nz=6, nfull=7, kind='d7',
                 SX=list(SX), SZ=list(SZ))
    other = [dict(name='zbar%d' % j, columns=lg['zbar'][j]) for j in range(12)]
    return dict(
        format='protosim-outer-v1', name='bb72c%d' % col, family='bb', n=n, k=12, d=6, dX=6, dZ=6,
        HX=HX.tolist(), HZ=HZ.tolist(), xL=xL.tolist(), zL=zL.tolist(),
        column=column, bit_of=bit_of, xmask=xmask, zcol=zcol, zkind=['outer'] * h, sched=sched,
        logical_name='zbar%d' % col, other_logicals=other,
        geometry=dict(l=6, m=6, A=[[3, 0], [0, 1], [0, 2]], B=[[0, 3], [1, 0], [2, 0]],
                      note='data/BB/baseline/bbcodes.py indexing; logicals_72.json symplectic basis, logical %d' % col),
    )


def emit_round(c, t0, zchecks=(), xchecks=(), extra_cx=None, nslots=None, noiseless=False, data_reset=None,
               x_links=True, reset_tick=None):
    if not D7 or extra_cx or nslots not in (6, 7):
        return _base.emit_round(c, t0, zchecks=zchecks, xchecks=xchecks, extra_cx=extra_cx, nslots=nslots,
                                noiseless=noiseless, data_reset=data_reset, x_links=x_links, reset_tick=reset_tick)
    zanc = [a for a, _ in zchecks]
    xanc = [a for a, _, _ in xchecks]
    if nslots == 6:
        assert not xchecks, 'a Z-only depth-7 round has no X checks'
    tz = t0 if reset_tick is None else min(reset_tick, t0)
    tx = (t0 + 1) if reset_tick is None else min(reset_tick, t0 + 1)
    # an ancilla is reset at the earliest one tick after its previous measurement
    if zanc:
        tz = max([tz] + [_LAST_MEAS.get(a, -10) + 1 for a in zanc])
        assert tz <= t0, (tz, t0)
    if xanc:
        tx = max([tx] + [_LAST_MEAS.get(a, -10) + 1 for a in xanc])
        assert tx <= t0 + 1, (tx, t0)
    if zanc:
        c.op(tz, 'R', zanc, noiseless=noiseless)
    if xanc:
        c.op(tx, 'RX', xanc, noiseless=noiseless)
    if data_reset is not None:
        opname, ids = data_reset
        c.op(t0, opname, list(ids), noiseless=noiseless)
    for k in range(1, nslots + 1):
        pairs = []
        for a, s in zchecks:
            for kk, q in s:
                if kk == k:
                    pairs += [q, a]
        for a, s, _ in xchecks:
            for kk, q in s:
                if kk == k:
                    pairs += [a, q]
        if pairs:
            c.op(t0 + k, 'CX', pairs, noiseless=noiseless)
    tmz = t0 + 7
    zrec = list(c.op(tmz, 'M', zanc, noiseless=noiseless)) if zanc else []
    xrec = []
    tmx = t0 + 8
    for a, _, mask in xchecks:
        if x_links and mask is not None:
            xrec += list(c.op(tmx, 'MX', [a], link=('OUTX', list(mask)), noiseless=noiseless))
        else:
            xrec += list(c.op(tmx, 'MX', [a], noiseless=noiseless))
    for a in zanc:
        _LAST_MEAS[a] = tmz
    for a in xanc:
        _LAST_MEAS[a] = tmx
    nxt = t0 + 8
    if noiseless and xanc:
        nxt = t0 + 9
    return zrec, xrec, nxt


_LAST_MEAS = {}


def reset_state():
    _LAST_MEAS.clear()
