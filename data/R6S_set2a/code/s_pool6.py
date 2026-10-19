"""Pooled paired evaluation of the set-2a arms over s2qj chunks (agent R6S, round 6, from R4S's s_pool.py).

Round 6: each candidate arm X also gets X@v for the round-6 catalyst posterior variants v (pw, w3, perq): the
recovered shot keeps its v4 decode and its est_cat becomes max(est_cat v4, est_cat v) (option B, only rejects more).
Needs <r6dir>/<stem>.r6.npz from rescore6.py (set R6DIR).  Extra output: calibration per variant and paired tests
against PROD_W30_A3 at Y = 0.01, 0.02, 0.03 and at the candidate's Y@P = 1e-5 and 1e-4.

Per chunk <stem>: bb6.npz (production pass), dec.npz and dec30.npz (recovered shots, W <= 20 and W <= 30), vol2.npz
(stop ticks, quiet preparations, volumes).  F comes from the exact engine record, failures are 1 - F > 1e-6, P limits
are the 90% Poisson limits of dmc_lib.  Arms:
  PROD, PROD_W30            production pass decode (light-shot rule W <= 20, or W <= 30)
  CAND, CAND_W30            + recovered shots of the Steane posterior (est + est_cat < 1e-2)
  CANDE2, CANDE3, CANDE2_W30  without the recovered shots that the early rejection E2 (E3) stops
  *_A3                      only attempts whose catalyst preparation slots are quiet (a firing preparation restarts
                            alone): attempts N * P(quiet), restarts in the volume
Volume per output = EV per attempt of the arm / yield.  Y@P=t: largest yield whose running mean P is at most t (point
estimate), with k at that cut.  Paired sign tests against PROD on the same shots at fixed Y.  Calibration of the
recovered shots: failures against the predicted count sum(est) per est decade.
    python s_pool.py <out_prefix> <stem> [<stem> ...]      (a stem may be a glob pattern)"""
import glob
import json
import os
import sys

import numpy as np
from scipy.stats import binomtest, poisson

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dmc_lib import Point  # noqa: E402

ECAP = 1e-2
FE = 1e-6
out = sys.argv[1]
stems = []
for a in sys.argv[2:]:
    g = sorted(glob.glob(a + '.vol2.npz'))
    stems += [f[:-len('.vol2.npz')] for f in g] if g else [a]
stems = [s for s in stems if all(os.path.exists(s + x) for x in ('.bb6.npz', '.dec.npz', '.vol2.npz'))]
NO30 = [s for s in stems if not os.path.exists(s + '.dec30.npz')]      # W30 arms then keep W <= 20 recovered shots
assert stems, 'no complete chunk'

R6DIR = os.environ.get('R6DIR', '')
V6 = ('pw', 'w3', 'perq', 'pwm', 'pwmb')
R7DIR = os.environ.get('R7DIR', '')
C = {k: [] for k in ('eP20', 'eP30', 'bP', 'qP', 'eR', 'bR', 'eR30', 'bR30', 'sE2', 'sE3', 'qR', 'ecat', 'pwXr', 'pwZr',
                     'pwZ30r', 'ch', 'idx', 'eP0') + tuple('ec6_' + v for v in V6)}
CHK = []
EVK = ('EV_prod', 'EV_cand', 'EV_E2', 'EV_E3', 'EV_A3_prod', 'EV_A3_cand', 'EV_A3_E2', 'EV_A3_E3')
EVs = {k: 0.0 for k in EVK}
N = 0
Nq = 0.0
chunks = []
for ci, st in enumerate(stems):
    z = np.load(st + '.bb6.npz')
    d = np.load(st + '.dec.npz')
    d30 = np.load(st + '.dec30.npz') if st not in NO30 else dict(idx_rec=d['idx_rec'], est30=d['est'], F30=d['F'],
                                                                     pwZ30=d['pwZ'])
    V = np.load(st + '.vol2.npz')
    nmax = int(V['n_total'])
    eng = json.load(open(st + '.engine.json'))['agg'] if os.path.exists(st + '.engine.json') else None
    assert eng is None or int(eng['shots']) == nmax
    assert np.array_equal(d30['idx_rec'], d['idx_rec'])
    assert float(d['ecut']) >= ECAP, 'truncated candidate decode in ' + st
    pq = float(V['p_quiet'])
    quiet = V['quiet']
    idx_p = z['idx']
    eP0 = 0.75 * np.minimum(z['pwX'], 0.5) + np.minimum(z['pwZ'], 0.5)
    wP = np.maximum(z['wX'].min(axis=1), z['wZ'].min(axis=1))
    C['eP0'].append(eP0)
    C['eP20'].append(np.where(wP <= 20, eP0, np.inf))
    C['eP30'].append(np.where(wP <= 30, eP0, np.inf))
    C['bP'].append(1 - z['F'])
    C['qP'].append(quiet[idx_p])
    idx_r = d['idx_rec']
    C['eR'].append(np.where(d['est'] < ECAP, d['est'], np.inf))
    C['bR'].append(1 - d['F'])
    C['eR30'].append(np.where(d30['est30'] < ECAP, d30['est30'], np.inf))
    C['bR30'].append(1 - d30['F30'])
    C['sE2'].append(V['t_E2'][idx_r] < 10 ** 9)
    C['sE3'].append(V['t_E3'][idx_r] < 10 ** 9)
    C['qR'].append(quiet[idx_r])
    C['ecat'].append(d['est_cat'])
    C['pwXr'].append(d['pwX'])
    C['pwZr'].append(d['pwZ'])
    C['pwZ30r'].append(d30['pwZ30'])
    C['ch'].append(np.full(len(idx_r), ci))
    C['idx'].append(idx_r)
    f6 = os.path.join(R6DIR, os.path.basename(st) + '.r6.npz') if R6DIR else ''
    r6 = np.load(f6) if f6 and os.path.exists(f6) else None
    if r6 is not None:
        assert np.array_equal(r6['idx_rec'], idx_r), 'r6 file not aligned with dec.npz in ' + st
        e4 = r6['est_v4']
        CHK.append(float(np.max(np.abs(np.log10(np.maximum(e4, 1e-300)) - np.log10(np.maximum(d['est_cat'], 1e-300)))))
                   if len(e4) else 0.0)
    r7 = np.load(os.path.join(R7DIR, os.path.basename(st) + '.r7.npz')) if R7DIR else None
    if r7 is None and os.path.exists(st + '.r6.npz'):        # chain output of r6score.py next to the chunk: pwmb
        _z = np.load(st + '.r6.npz')
        r7 = dict(idx_rec=_z['idx_rec'], est_pwmb=_z['est_cat_v6'], est_pwm=_z['est_cat_v6'])
    if r7 is not None:
        assert np.array_equal(r7['idx_rec'], idx_r), 'r7 file not aligned with dec.npz in ' + st
    for v in V6:
        src = r7 if v in ('pwm', 'pwmb') else r6
        if src is None:
            C['ec6_' + v].append(np.array(d['est_cat'], float))
            continue
        C['ec6_' + v].append(np.maximum(d['est_cat'], src['est_' + v]))
    for k in EVK:
        EVs[k] += float(V[k]) * nmax * (pq if 'A3' in k else 1.0)
    N += nmax
    Nq += nmax * pq
    chunks.append(dict(stem=os.path.basename(st), n=nmax, p_quiet=pq, n_prod=int(np.isfinite(C['eP20'][-1]).sum()),
                       n_rec=int(np.isfinite(C['eR'][-1]).sum())))
C = {k: np.concatenate(v) for k, v in C.items()}
for k in EVK:
    EVs[k] /= (Nq if 'A3' in k else N)
eP20, eP30, bP, qP = C['eP20'], C['eP30'], C['bP'], C['qP']
eR, bR, eR30, bR30, sE2, sE3, qR = C['eR'], C['bR'], C['eR30'], C['bR30'], C['sE2'], C['sE3'], C['qR']
INF = np.full(len(eR), np.inf)
arms = {
    'PROD': (eP20, bP, INF, bR, EVs['EV_prod'], N),
    'PROD_W30': (eP30, bP, INF, bR, EVs['EV_prod'], N),
    'CAND': (eP20, bP, eR, bR, EVs['EV_cand'], N),
    'CAND_W30': (eP30, bP, eR30, bR30, EVs['EV_cand'], N),
    'CANDE2': (eP20, bP, np.where(sE2, np.inf, eR), bR, EVs['EV_E2'], N),
    'CANDE3': (eP20, bP, np.where(sE3, np.inf, eR), bR, EVs['EV_E3'], N),
    'CANDE2_W30': (eP30, bP, np.where(sE2, np.inf, eR30), bR30, EVs['EV_E2'], N),
    'PROD_A3': (np.where(qP, eP20, np.inf), bP, INF, bR, EVs['EV_A3_prod'], Nq),
    'PROD_W30_A3': (np.where(qP, eP30, np.inf), bP, INF, bR, EVs['EV_A3_prod'], Nq),
    'CAND_A3': (np.where(qP, eP20, np.inf), bP, np.where(qR, eR, np.inf), bR, EVs['EV_A3_cand'], Nq),
    'CAND_W30_A3': (np.where(qP, eP30, np.inf), bP, np.where(qR, eR30, np.inf), bR30, EVs['EV_A3_cand'], Nq),
    'CANDE2_A3': (np.where(qP, eP20, np.inf), bP, np.where(qR & ~sE2, eR, np.inf), bR, EVs['EV_A3_E2'], Nq),
    'CANDE2_W30_A3': (np.where(qP, eP30, np.inf), bP, np.where(qR & ~sE2, eR30, np.inf), bR30, EVs['EV_A3_E2'], Nq),
    # R4S variants fixed on R3S's chunks before any 72xxx data: recovered shots only below est 1e-4 (the range where
    # their calibration held on s63001), or their est scaled by 5 (s63001: 37 failures where sum(est) = 8.7 above 1e-4)
    'CANDE2_W30_A3_cap4': (np.where(qP, eP30, np.inf), bP, np.where(qR & ~sE2 & (eR30 <= 1e-4), eR30, np.inf), bR30,
                           EVs['EV_A3_E2'], Nq),
    'CANDE2_W30_A3_x5': (np.where(qP, eP30, np.inf), bP, np.where(qR & ~sE2, 5 * eR30, np.inf), bR30, EVs['EV_A3_E2'], Nq),
}
ecat = C['ecat']
for v in V6:
    dlt = C['ec6_' + v] - ecat
    e_new = np.where(np.isfinite(eR), eR + dlt, np.inf)
    e_new = np.where(e_new < ECAP, e_new, np.inf)
    e30_new = np.where(np.isfinite(eR30), eR30 + dlt, np.inf)
    e30_new = np.where(e30_new < ECAP, e30_new, np.inf)
    C['eR_' + v], C['eR30_' + v] = e_new, e30_new
    todo = (('CAND', 'CANDE2_W30_A3', 'CAND_W30_A3', 'CANDE2_W30', 'CAND_W30', 'CANDE2', 'CAND_A3', 'CANDE2_A3')
            if v in ('pw', 'pwm', 'pwmb') else ('CANDE2_W30_A3', 'CAND_W30_A3', 'CAND_W30'))
    for nm in todo:
        w30 = 'W30' in nm
        er = e30_new if w30 else e_new
        sel = np.ones(len(er), bool)
        if 'E2' in nm:
            sel &= ~sE2
        if 'A3' in nm:
            sel &= qR
        e1, b1, _, b2, EV, nt = arms[nm]
        arms[nm + '@' + v] = (e1, b1, np.where(sel, er, np.inf), b2, EV, nt)
YS = (0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01)


def y_at_p(pt, P0):
    n = np.arange(1, len(pt.est) + 1)
    P = pt.cs[1:] / n
    okn = np.flatnonzero(P <= P0)
    if not len(okn):
        return None
    return pt.at_n(int(okn[-1]) + 1)


pts = {}
res = dict(n_total=N, n_quiet_attempts=Nq, p_quiet=Nq / N, chunks=chunks, EV=EVs, arms={},
           no_w30_supplement=[os.path.basename(s) for s in NO30])
for nm, (e1, b1, e2, b2, EV, nt) in arms.items():
    pt = Point(np.concatenate([e1, e2]), np.concatenate([b1, b2]), nt)
    pts[nm] = pt
    al = pt.all()
    r = dict(n_attempts=float(nt), EV=float(EV), Ymax=al['A'], k_all=al['k'], n_all=al['n_acc'], P_all=al['P'],
             V_out_Ymax=float(EV) / al['A'])
    for Y in YS:
        q = pt.at_yield(Y)
        if q is not None:
            q['V_out'] = float(EV) / Y
        r['Y%.2f' % Y] = q
    for P0 in (1e-5, 1e-4):
        q = y_at_p(pt, P0)
        if q is not None:
            q['V_out'] = float(EV) / q['A']
        r['YatP%.0e' % P0] = q
    r['frontier'] = [dict(A=q['A'], P=q['P'], P_hi=q['P_hi'], k=q['k'], n=q['n_acc'], cut=q['cut'])
                     for q in pt.frontier(40)]          # P(Y) points of the arm
    res['arms'][nm] = r


def paired(base, cand, Y):
    """failures gained and lost on the shots whose decision changes between two arms cut at the same yield Y (an arm
    that never reaches Y keeps all its accepted shots)"""
    e1b, b1b, e2b, b2b, _, _ = arms[base]
    e1c, b1c, e2c, b2c, _, _ = arms[cand]
    qb, qc = pts[base].at_yield(Y), pts[cand].at_yield(Y)
    cb = qb['cut'] if qb else pts[base].all()['cut']
    cc = qc['cut'] if qc else pts[cand].all()['cut']
    accb = np.concatenate([e1b <= cb, e2b <= cb])
    accc = np.concatenate([e1c <= cc, e2c <= cc])
    badb = np.concatenate([b1b, b2b]) > FE
    badc = np.concatenate([b1c, b2c]) > FE
    lost = accb & ~accc
    gained = accc & ~accb
    fl, fg = int((badb & lost).sum()), int((badc & gained).sum())
    p = binomtest(fl, fl + fg).pvalue if fl + fg else 1.0
    return dict(Y=Y, base=base, cand=cand, base_reaches=qb is not None, cand_reaches=qc is not None, lost=int(lost.sum()),
                gained=int(gained.sum()), fail_lost=fl, fail_gained=fg, k_base=int((badb & accb).sum()),
                k_cand=int((badc & accc).sum()), n_base=int(accb.sum()), n_cand=int(accc.sum()), sign_p=p)


yb = pts['PROD'].all()['A']
Yp = sorted({y for y in (0.01, 0.02, 0.03, 0.05, 0.1, 0.15, 0.2, 0.3) if y <= yb} | {round(yb, 6)})
pr = {}
for cand in arms:
    if cand == 'PROD' or '@' in cand:
        continue
    pr[cand] = [paired('PROD', cand, Y) for Y in Yp] + [dict(paired('PROD', cand, 1.0), note='all accepted')]
res['paired_vs_PROD'] = pr
# round 6: every candidate arm against the adopted arm PROD_W30_A3, at Y = 0.01, 0.02, 0.03 and at the candidate's
# own Y@P = 1e-5 and 1e-4 cuts
prw = {}
for cand in arms:
    if not cand.startswith('CAND') or cand.endswith(('_cap4', '_x5')):
        continue
    lst = [dict(paired('PROD_W30_A3', cand, Y), at='Y=%.2f' % Y) for Y in (0.01, 0.02, 0.03)]
    for P0 in (1e-5, 1e-4):
        q = y_at_p(pts[cand], P0)
        if q is not None:
            lst.append(dict(paired('PROD_W30_A3', cand, q['A']), at='Y@P=%.0e of cand' % P0))
    prw[cand] = lst
res['paired_vs_PROD_W30_A3'] = prw
# one rule at a time between candidate arms, at yields both arms reach
STEPS2 = (('PROD', 'PROD_W30'), ('CAND', 'CAND_W30'), ('CAND', 'CANDE2'), ('CAND_W30', 'CANDE2_W30'),
          ('CANDE2_W30', 'CANDE2_W30_A3'), ('CANDE2_A3', 'CANDE2_W30_A3'), ('CAND_W30_A3', 'CANDE2_W30_A3'),
          ('PROD_W30_A3', 'CANDE2_W30_A3'), ('CANDE2_W30_A3', 'CANDE2_W30_A3_cap4'), ('CANDE2_W30_A3', 'CANDE2_W30_A3_x5'),
          ('CANDE2_W30_A3', 'CANDE2_W30_A3@pw'), ('CANDE2_W30_A3', 'CANDE2_W30_A3@w3'),
          ('CANDE2_W30_A3', 'CANDE2_W30_A3@perq'), ('CAND_W30_A3', 'CAND_W30_A3@pw'), ('CAND_W30', 'CAND_W30@pw'),
          ('CAND', 'CAND@pw'), ('CAND_W30_A3@pw', 'CANDE2_W30_A3@pw'), ('CANDE2_W30_A3', 'CANDE2_W30_A3@pwm'), ('CANDE2_W30_A3', 'CANDE2_W30_A3@pwmb'), ('CAND_W30_A3', 'CAND_W30_A3@pwmb'),
          ('CANDE2_W30_A3@pw', 'CANDE2_W30_A3@pwm'), ('CANDE2_W30_A3@pwm', 'CANDE2_W30_A3@pwmb'),
          ('CAND_W30_A3', 'CAND_W30_A3@pwm'), ('CAND_W30_A3@pwm', 'CANDE2_W30_A3@pwm'))
pr2 = {}
for b_, c_ in STEPS2:
    ym = min(pts[b_].all()['A'], pts[c_].all()['A'])
    ys = sorted({y for y in (0.01, 0.02, 0.03, 0.05, 0.07, 0.1, 0.15, 0.2, 0.25, 0.3) if y <= ym} | {round(ym, 6)})
    pr2['%s->%s' % (b_, c_)] = [paired(b_, c_, Y) for Y in ys]
res['paired_steps'] = pr2
# calibration of the recovered shots: failures against sum(est) per est decade
EDG = (0.0, 1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2)


def calib(e, b, sel):
    rows = []
    for lo, hi in zip(EDG[:-1], EDG[1:]):
        m = sel & np.isfinite(e) & (e > lo) & (e <= hi)
        n = int(m.sum())
        k = int((b[m] > FE).sum())
        pred = float(e[m].sum())
        pv = float(poisson.sf(k - 1, pred)) if k > 0 and pred > 0 else (1.0 if k == 0 else 0.0)
        rows.append(dict(lo=lo, hi=hi, n=n, k=k, pred=pred, S=float(b[m].sum()), p_excess=pv))
    cum = []
    for t in EDG[1:]:
        m = sel & np.isfinite(e) & (e <= t)
        k = int((b[m] > FE).sum())
        pred = float(e[m].sum())
        cum.append(dict(t=t, n=int(m.sum()), k=k, pred=pred,
                        p_excess=float(poisson.sf(k - 1, pred)) if k > 0 and pred > 0 else (1.0 if k == 0 else 0.0)))
    return dict(bins=rows, cum=cum)


ALL = np.ones(len(eR), bool)
res['calib'] = {
    'rec_W20_all': calib(eR, bR, ALL),
    'rec_W30_all': calib(eR30, bR30, ALL),
    'rec_W20_notE2': calib(eR, bR, ~sE2),
    'rec_W30_notE2': calib(eR30, bR30, ~sE2),
    'rec_W30_notE2_quiet': calib(eR30, bR30, ~sE2 & qR),
    'rec_W30_notE2_quiet@pw': calib(C['eR30_pw'], bR30, ~sE2 & qR),
    'rec_W30_notE2_quiet@w3': calib(C['eR30_w3'], bR30, ~sE2 & qR),
    'rec_W30_notE2_quiet@perq': calib(C['eR30_perq'], bR30, ~sE2 & qR),
    'rec_W30_notE2_quiet@pwm': calib(C['eR30_pwm'], bR30, ~sE2 & qR),
    'rec_W30_notE2_quiet@pwmb': calib(C['eR30_pwmb'], bR30, ~sE2 & qR),
    'rec_W30_quiet@pwm': calib(C['eR30_pwm'], bR30, qR),
    'rec_W30_quiet@pw': calib(C['eR30_pw'], bR30, qR),
    'rec_W30_all@pw': calib(C['eR30_pw'], bR30, ALL),
    'rec_W20_notE2_quiet@pw': calib(C['eR_pw'], bR, ~sE2 & qR),
    'rec_W20_notE2_quiet': calib(eR, bR, ~sE2 & qR),
    'rec_W30_notE2_quiet_x5': calib(np.minimum(5 * eR30, 1e-2), bR30, ~sE2 & qR & (5 * eR30 <= 1e-2)),
    'rec_W30_E2stopped': calib(eR30, bR30, sE2),
    'rec_W30_E3stopped': calib(eR30, bR30, sE3),
    'prod_W20': calib(eP20, bP, np.ones(len(eP20), bool)),
    'prod_W30': calib(eP30, bP, np.ones(len(eP30), bool)),
}
res['stopped'] = {
    'E2_W20': [int((np.isfinite(eR) & sE2).sum()), int((np.isfinite(eR) & sE2 & (bR > FE)).sum())],
    'E3_W20': [int((np.isfinite(eR) & sE3).sum()), int((np.isfinite(eR) & sE3 & (bR > FE)).sum())],
    'E2_W30': [int((np.isfinite(eR30) & sE2).sum()), int((np.isfinite(eR30) & sE2 & (bR30 > FE)).sum())],
    'E3_W30': [int((np.isfinite(eR30) & sE3).sum()), int((np.isfinite(eR30) & sE3 & (bR30 > FE)).sum())],
    'E2_any_rec': [int(sE2.sum()), int((sE2 & (bR > FE)).sum())],
}
# accepted recovered failures at est30 <= 1e-4 (any arm), for tracing
fl = np.flatnonzero(np.isfinite(eR30) & (eR30 <= 1e-4) & (bR30 > FE))
res['rec_fail_low'] = [dict(chunk=chunks[int(C['ch'][i])]['stem'], row=int(C['idx'][i]), est30=float(eR30[i]),
                            est=float(eR[i]), est_cat=float(C['ecat'][i]), pwX=float(C['pwXr'][i]),
                            pwZ30=float(C['pwZ30r'][i]), F=float(1 - bR30[i]), E2=bool(sE2[i]), E3=bool(sE3[i]),
                            quiet=bool(qR[i])) for i in fl[:50]]
fl6 = np.flatnonzero(np.isfinite(C['eR30_pw']) & (C['eR30_pw'] <= 1e-4) & (bR30 > FE))
res['rec_fail_low_pw'] = [dict(chunk=chunks[int(C['ch'][i])]['stem'], row=int(C['idx'][i]), est30_pw=float(C['eR30_pw'][i]),
                               est30=float(eR30[i]), est_cat=float(C['ecat'][i]), est_cat_pw=float(C['ec6_pw'][i]),
                               F=float(1 - bR30[i]), E2=bool(sE2[i]), quiet=bool(qR[i])) for i in fl6[:50]]
fl7 = np.flatnonzero(np.isfinite(C['eR30_pwm']) & (C['eR30_pwm'] <= 1e-4) & (bR30 > FE))
res['rec_fail_low_pwm'] = [dict(chunk=chunks[int(C['ch'][i])]['stem'], row=int(C['idx'][i]), est30_pwm=float(C['eR30_pwm'][i]),
                                est_cat=float(C['ecat'][i]), est_cat_pwm=float(C['ec6_pwm'][i]), F=float(1 - bR30[i]),
                                E2=bool(sE2[i]), quiet=bool(qR[i])) for i in fl7[:50]]
res['check_v4_max_log10_diff'] = max(CHK) if CHK else 0.0
json.dump(res, open(out + '.json', 'w'), indent=1, default=float)


def fp(q):
    if q is None:
        return '-'
    return ('<%.1e (0)' % q['P_hi']) if q['k'] == 0 else ('%.1e (%d)' % (q['P'], q['k']))


L = []
L.append('pool of %d chunks, %d attempts (%d with quiet preparation, P(quiet) %.3f)' % (len(stems), N, Nq, Nq / N))
L.append('| arm | Ymax (k) | P@Y=0.05 | P@Y=0.03 | P@Y=0.02 | P@Y=0.01 | Y@P=1e-5 (k) | Y@P=1e-4 (k) | EV/att | V/out @1e-5 | V/out @1e-4 |')
L.append('|---|---|---|---|---|---|---|---|---|---|---|')
for nm, r in res['arms'].items():
    q5, q4 = r['YatP1e-05'], r['YatP1e-04']
    L.append('| %s | %.4f (%d) | %s | %s | %s | %s | %s | %s | %.0f | %s | %s |' % (
        nm, r['Ymax'], r['k_all'], fp(r['Y0.05']), fp(r['Y0.03']), fp(r['Y0.02']), fp(r['Y0.01']),
        '-' if q5 is None else '%.4f (%d)' % (q5['A'], q5['k']), '-' if q4 is None else '%.4f (%d)' % (q4['A'], q4['k']),
        r['EV'], '-' if q5 is None else '%.3g' % q5['V_out'], '-' if q4 is None else '%.3g' % q4['V_out']))
L.append('')
L.append('paired vs PROD (Y: k_base -> k_cand, failures lost/gained on changed shots, sign p):')
for cand, lst in pr.items():
    L.append('  %-14s ' % cand + '; '.join('Y=%.4f %d->%d (-%d +%d, p=%.2g)' % (
        x['Y'], x['k_base'], x['k_cand'], x['fail_lost'], x['fail_gained'], x['sign_p']) for x in lst))
L.append('')
L.append('paired vs PROD_W30_A3 (cut: k_base -> k_cand, failures lost/gained on changed shots, sign p):')
for cand, lst in prw.items():
    L.append('  %-22s ' % cand + '; '.join('%s Y=%.4f %d->%d (-%d +%d, p=%.2g)' % (
        x['at'], x['Y'], x['k_base'], x['k_cand'], x['fail_lost'], x['fail_gained'], x['sign_p']) for x in lst))
L.append('')
L.append('one rule at a time (Y: k_base -> k_cand, failures lost/gained, sign p):')
for nm, lst in pr2.items():
    L.append('  %-34s ' % nm + '; '.join('Y=%.4f %d->%d (-%d +%d, p=%.2g)' % (
        x['Y'], x['k_base'], x['k_cand'], x['fail_lost'], x['fail_gained'], x['sign_p']) for x in lst))
L.append('')
L.append('v4 reproduction check: max |log10 est_cat r6 v4 - dec.npz| = %.2g' % res['check_v4_max_log10_diff'])
for key in ('rec_W30_notE2_quiet', 'rec_W30_notE2_quiet@pw', 'rec_W30_notE2_quiet@w3', 'rec_W30_notE2_quiet@perq',
            'rec_W30_notE2_quiet@pwm', 'rec_W30_notE2_quiet@pwmb', 'rec_W30_quiet@pwm',
            'rec_W30_quiet@pw', 'rec_W30_all@pw', 'rec_W20_notE2_quiet', 'rec_W20_notE2_quiet@pw', 'rec_W30_all',
            'rec_W30_E2stopped', 'prod_W30'):
    L.append('calibration %s (bins: n, k, pred, p_excess):' % key)
    L.append('  ' + '; '.join('(%.0e,%.0e] %d %d %.2g %.2g' % (b['lo'], b['hi'], b['n'], b['k'], b['pred'], b['p_excess'])
                              for b in res['calib'][key]['bins']))
L.append('stopped [n, fail]: ' + json.dumps(res['stopped']))
L.append('recovered failures at est30 <= 1e-4: %d (v4), %d (pw), %d (pwm)' % (len(fl), len(fl6), len(fl7)))
for x in res['rec_fail_low_pwm'][:12]:
    L.append('  pwm ' + json.dumps(x))
for x in res['rec_fail_low_pw'][:12]:
    L.append('  pw ' + json.dumps(x))
for x in res['rec_fail_low'][:12]:
    L.append('  ' + json.dumps(x))
open(out + '.txt', 'w').write('\n'.join(L) + '\n')
print('\n'.join(L))
