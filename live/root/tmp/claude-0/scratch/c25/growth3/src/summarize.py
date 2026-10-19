"""Direct-MC summary of the pass plus growth (agent G3), with the helpers of c25/dmc (counted failures, 90% one-sided
upper limits, no models).

    python3 summarize.py <design> <noise> <p> [--dir DIR] [--json out.json]

Per design point: all chunk npz files of g3run.py in DIR.  Score = -min(gX, gZ) (a cut on the joint gap).  For
reference the same shots without growth (the pass with its ideal final round, production decoder: score
-min(gX0, gZ0) and the production estimate 0.75 pwX0 + pwZ0).  Volume per accepted output:
    V = (EV_pass + V_growth * N_ok / N_total) / A,
EV_pass = expected pass qudit-rounds per attempt (mean of the chunks' vol.json / volf.json), V_growth = growth
qubit-rounds (live qubit-ticks of the growth / ticks per round, 11 for SI1000, 6 for SD6), N_ok = catalyst-accepted
shots (the growth runs only for them).
"""
import argparse
import glob
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
sys.path.insert(0, C.SCR + '/c25/dmc')
from dmc_lib import Point, fmt  # noqa: E402

YS = (0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005, 0.001)


def load(name, noise, p, d):
    files = sorted(glob.glob(os.path.join(d, '%s.%s.%s.s*.npz' % (name, noise, p))))
    zs = [np.load(f) for f in files]
    return files, zs


def ev_pass(name, noise, p):
    vals = []
    for dd in C.PROD_DIRS:
        for f in glob.glob('%s/%s.%s.%s.s*.vol*.json' % (dd, name, noise, p)):
            try:
                v = json.load(open(f))
            except Exception:
                continue
            if 'EV_rounds' in v:
                vals.append((f, float(v['EV_rounds'])))
    # prefer volf (factories included, set 3a) over vol for the same chunk
    by = {}
    for f, v in vals:
        tag = re.sub(r'\.vol[f]?\.json$', '', f)
        if tag not in by or '.volf.' in f:
            by[tag] = v
    return (float(np.mean(list(by.values()))), len(by)) if by else (None, 0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('design')
    ap.add_argument('noise')
    ap.add_argument('p')
    ap.add_argument('--dir', default=C.G3)
    ap.add_argument('--json', default=None)
    a = ap.parse_args()
    files, zs = load(a.design, a.noise, a.p, a.dir)
    if not zs:
        print('no files')
        return
    cat = lambda k: np.concatenate([z[k] for z in zs])  # noqa: E731
    nt = sum(int(z['n_total']) for z in zs)
    F = cat('F')
    gmin = np.minimum(cat('gX'), cat('gZ'))
    pt = Point(-gmin, 1 - F, nt, dict(files=[os.path.basename(f) for f in files]))
    res = dict(design=a.design, noise=a.noise, p=a.p, n_total=nt, n_ok=int(len(F)), chunks=len(zs),
               fails_gap0=int((1 - F > 1e-6).sum()))
    ref = None
    if all('F0' in z.files for z in zs):
        F0 = cat('F0')
        ref = dict(gap=Point(-np.minimum(cat('gX0'), cat('gZ0')), 1 - F0, nt),
                   est=Point(0.75 * cat('pwX0') + cat('pwZ0'), 1 - F0, nt))
        res['fails_gap0_pass_only'] = int((1 - F0 > 1e-6).sum())
    # volume
    import growth
    oi = C.OuterInfo(C.pir_path(a.design, a.noise, a.p))
    G = growth.Growth(oi.R, oi.C, 15, 5, a.noise, float(a.p))
    rs = G.resources()
    tpr = 11.0 if a.noise == 'SI1000' else 6.0
    Vg = rs['qubit_ticks'] / tpr
    EV, nvol = ev_pass(a.design, a.noise, a.p)
    res['growth'] = dict(rs, qubit_rounds=Vg, ticks_per_round=tpr)
    res['EV_pass'] = EV
    res['EV_pass_chunks'] = nvol
    res['ok_per_attempt'] = len(F) / nt

    def vol(r):
        if r is None or EV is None:
            return None
        return (EV + Vg * len(F) / nt) / r['A']
    rows = []
    print('%s %s p=%s: %d chunks, N_total %d, catalyst-accepted %d, failures at gap 0: %d (pass alone %s)' % (
        a.design, a.noise, a.p, len(zs), nt, len(F), res['fails_gap0'], res.get('fails_gap0_pass_only')))
    print('growth: %d qubits, %d compiled ticks, %.0f qubit-rounds per run; EV_pass %s qudit-rounds per attempt (%d chunks)' % (
        rs['qubits'], rs['compiled_ticks'], Vg, ('%.0f' % EV) if EV else '-', nvol))
    for Y in YS:
        r = pt.at_yield(Y)
        rr = ref['gap'].at_yield(Y) if ref else None
        re_ = ref['est'].at_yield(Y) if ref else None
        rows.append(dict(Y=Y, joint=r, joint_V=vol(r), pass_gap=rr, pass_est=re_))
        print('Y %-6g joint: %-58s V %s | pass alone (gap): %s' % (Y, fmt(r), ('%.3g' % vol(r)) if vol(r) else '-', fmt(rr)))
    r = pt.all()
    rows.append(dict(Y='all', joint=r, joint_V=vol(r)))
    print('all      joint: %s' % fmt(r))
    res['rows'] = rows
    res['frontier'] = [dict(x, V=vol(x)) for x in pt.frontier(40)]
    if a.json:
        json.dump(res, open(a.json, 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
