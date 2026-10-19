"""Paired evaluation of the set-2a candidate arms against production on the same attempts (agent R3S, round 3).

Arms (all on the attempts s < nmax of one chunk; F from the exact engine record; failures 1 - F > 1e-6; dmc_lib 90%
Poisson limits):
  PROD       production pass decode (bb6.npz: est = 0.75 min(pwX,.5) + min(pwZ,.5), light-shot rule W <= 20)
  PROD_W30   production with the light-shot rule W <= 30
  CAND       PROD + the recovered shots of s_dec.py (est + est_cat, total < 1e-2, W <= 20)
  CAND_W30   PROD_W30 + the recovered shots (recovered shots keep W <= 20)
  CANDE2/E3  CAND without the recovered shots that the early rejection E2/E3 of s_vol2.py stops
  CANDE2_W30
  *_A3       agent E's restart of a catalyst preparation that fires: only shots with quiet CPREP slots, attempts
             nmax * P(quiet), restarts cost the preparation volume (s_vol2.py)
Volume per output: EV per attempt of the arm (s_vol2.py, real-time stops, blocks counted when consumed) / yield.
When the candidate decode was truncated (est_cat order), cuts at or above its ecut are flagged.
    python3 s_eval2.py <post.pkl> <bb6.npz> <dec.npz> <vol2.npz> <out.json> <nmax>"""
import sys, json, pickle
import numpy as np
sys.path.insert(0, __import__('os').path.dirname(__import__('os').path.abspath(__file__)))  # local copy of c25/dmc/dmc_lib.py
from dmc_lib import Point
from scipy.stats import binomtest

fpost, fbb, fdec, fvol, out = sys.argv[1:6]
nmax = int(sys.argv[6])
fdec30 = sys.argv[7] if len(sys.argv) > 7 else None      # s_w30.py output: recovered shots under W <= 30
ECAP = 1e-2
FE = 1e-6
post = pickle.load(open(fpost, 'rb'))
s_all = post['res']['s']
z = np.load(fbb)
d = np.load(fdec)
V = np.load(fvol)
assert int(V['n_total']) == nmax
pq = float(V['p_quiet'])
quiet = V['quiet']
ecut = float(d['ecut'])
ecut = np.inf if ecut >= ECAP else ecut
# production
idx_p = z['idx']
kp = idx_p < len(s_all)                 # the posterior may cover a prefix of the chunk (rows s < nmax)
kp[kp] = s_all[idx_p[kp]] < nmax
idx_p = idx_p[kp]
eP0 = 0.75 * np.minimum(z['pwX'][kp], 0.5) + np.minimum(z['pwZ'][kp], 0.5)
wP = np.maximum(z['wX'][kp].min(axis=1), z['wZ'][kp].min(axis=1))
bP = 1 - z['F'][kp]
eP20 = np.where(wP <= 20, eP0, np.inf)
eP30 = np.where(wP <= 30, eP0, np.inf)
# recovered
idx_r = d['idx_rec']
kr = s_all[idx_r] < nmax
idx_r = idx_r[kr]
eR = np.where(d['est'][kr] < ECAP, d['est'][kr], np.inf)
bR = 1 - d['F'][kr]
if fdec30:
    d30 = np.load(fdec30)
    assert np.array_equal(d30['idx_rec'], d['idx_rec'])
    eR30 = np.where(d30['est30'][kr] < ECAP, d30['est30'][kr], np.inf)
    bR30 = 1 - d30['F30'][kr]
else:
    eR30, bR30 = eR, bR
stopE2 = V['t_E2'][idx_r] < 10 ** 9
stopE3 = V['t_E3'][idx_r] < 10 ** 9
qP, qR = quiet[idx_p], quiet[idx_r]
none = np.zeros(0)
arms = {
    'PROD': (eP20, bP, none, none, V['EV_prod'], nmax),
    'PROD_W30': (eP30, bP, none, none, V['EV_prod'], nmax),
    'CAND': (eP20, bP, eR, bR, V['EV_cand'], nmax),
    'CAND_W30': (eP30, bP, eR30, bR30, V['EV_cand'], nmax),
    'CANDE2': (eP20, bP, np.where(stopE2, np.inf, eR), bR, V['EV_E2'], nmax),
    'CANDE3': (eP20, bP, np.where(stopE3, np.inf, eR), bR, V['EV_E3'], nmax),
    'CANDE2_W30': (eP30, bP, np.where(stopE2, np.inf, eR30), bR30, V['EV_E2'], nmax),
    'PROD_A3': (np.where(qP, eP20, np.inf), bP, none, none, V['EV_A3_prod'], nmax * pq),
    'CAND_A3': (np.where(qP, eP20, np.inf), bP, np.where(qR, eR, np.inf), bR, V['EV_A3_cand'], nmax * pq),
    'CANDE2_A3': (np.where(qP, eP20, np.inf), bP, np.where(qR & ~stopE2, eR, np.inf), bR, V['EV_A3_E2'], nmax * pq),
    'CANDE2_W30_A3': (np.where(qP, eP30, np.inf), bP, np.where(qR & ~stopE2, eR30, np.inf), bR30, V['EV_A3_E2'], nmax * pq),
}
YS = (0.1, 0.05, 0.03, 0.02)


def y_at_p(pt, P0):
    n = np.arange(1, len(pt.est) + 1)
    P = pt.cs[1:] / n
    okn = np.flatnonzero(P <= P0)
    if not len(okn):
        return None
    return pt.at_n(int(okn[-1]) + 1)


res = dict(n_total=nmax, ecut=ecut, p_quiet=pq, n_prod=int(np.isfinite(eP20).sum()), n_rec=int(np.isfinite(eR).sum()),
           vol={k: float(V[k]) for k in V.files if k.startswith('EV') or k.startswith('V_')}, arms={})
pts = {}
for nm, (e1, b1, e2, b2, EV, nt) in arms.items():
    pt = Point(np.concatenate([e1, e2]), np.concatenate([b1, b2]), nt)
    pts[nm] = pt
    a = pt.all()
    r = dict(n_attempts=float(nt), EV=float(EV), Ymax=a['A'], k_all=a['k'], P_all=a['P'], P_hi_all=a['P_hi'],
             cut_all=a['cut'], resolved_all=bool(a['cut'] < ecut), V_out_Ymax=float(EV) / a['A'])
    for Y in YS:
        q = pt.at_yield(Y)
        if q is not None:
            q['resolved'] = bool(q['cut'] < ecut)
            q['V_out'] = float(EV) / Y
        r['Y%.2f' % Y] = q
    for P0 in (1e-5, 1e-4):
        q = y_at_p(pt, P0)
        if q is not None:
            q['resolved'] = bool(q['cut'] < ecut)
            q['V_out'] = float(EV) / q['A']
        r['YatP%.0e' % P0] = q
    res['arms'][nm] = r


def paired(base, cand, Y):
    """decisions that change between two arms at matched yield Y (both cuts at that yield, or the arm's max)"""
    e1b, _, e2b, b2b, _, _ = arms[base]
    e1c, _, e2c, b2c, _, _ = arms[cand]
    qb, qc = pts[base].at_yield(Y), pts[cand].at_yield(Y)
    cb = qb['cut'] if qb else pts[base].all()['cut']
    cc = qc['cut'] if qc else pts[cand].all()['cut']
    accb = np.concatenate([e1b <= cb, (e2b <= cb) if len(e2b) else np.zeros(len(eR), bool)])
    accc = np.concatenate([e1c <= cc, (e2c <= cc) if len(e2c) else np.zeros(len(eR), bool)])
    # recovered shots: a shot's F may differ between the W20 and W30 decodes only if its Z decode was skipped in W20
    badb = np.concatenate([bP, b2b if len(e2b) else bR]) > FE
    badc = np.concatenate([bP, b2c if len(e2c) else bR]) > FE
    lost = accb & ~accc
    gained = accc & ~accb
    fl, fg = int((badb & lost).sum()), int((badc & gained).sum())
    bad = badc
    p = binomtest(fl, fl + fg).pvalue if fl + fg else 1.0
    return dict(Y=Y, base_cut=cb, cand_cut=cc, resolved=bool(cc < ecut), lost=int(lost.sum()), gained=int(gained.sum()),
                fail_lost=fl, fail_gained=fg, k_base=int((badb & accb).sum()), k_cand=int((badc & accc).sum()),
                n_base=int(accb.sum()), n_cand=int(accc.sum()), sign_p=p)


pr = {}
for cand in ('PROD_W30', 'CAND', 'CAND_W30', 'CANDE2', 'CANDE3', 'CANDE2_W30'):
    yb = pts['PROD'].all()['A']
    pr[cand] = [paired('PROD', cand, Y) for Y in sorted({yb, 0.03, 0.02, 0.01}) if Y <= yb + 1e-12]
    pr[cand].append(dict(paired('PROD', cand, 1.0), note='all accepted in both arms'))
pr['CAND_A3'] = [dict(paired('PROD_A3', 'CAND_A3', 1.0), note='all accepted')]
res['paired_vs_PROD'] = pr
hist = {}
for t in (1e-7, 1e-6, 1e-5, 1e-4, 1e-3, 1e-2):
    s_ = eR <= t
    hist['%.0e' % t] = [int(s_.sum()), int((bR[s_] > FE).sum())]
res['recovered_by_est'] = hist
res['recovered_stopped_by_E2'] = [int((np.isfinite(eR) & stopE2).sum()), int((np.isfinite(eR) & stopE2 & (bR > FE)).sum())]
res['recovered_stopped_by_E3'] = [int((np.isfinite(eR) & stopE3).sum()), int((np.isfinite(eR) & stopE3 & (bR > FE)).sum())]
json.dump(res, open(out, 'w'), indent=1, default=float)


def fp(q):
    if q is None:
        return '-'
    s = ('<%.1e (0)' % q['P_hi']) if q['k'] == 0 else ('%.1e (%d)' % (q['P'], q['k']))
    return s + ('' if q.get('resolved', True) else '*')


print('attempts %d, production accepted %d, recovered accepted %d; candidate exact below est %.3g; P(quiet prep) %.3f' % (
    nmax, res['n_prod'], res['n_rec'], ecut, pq))
print('%-14s %8s %7s %-12s %-12s %-12s %-12s %-16s %9s %9s' % ('arm', 'EV/att', 'Ymax', 'k(all)', 'P@Y=.05', 'P@Y=.03',
                                                               'P@Y=.02', 'Y@P<=1e-5 (k)', 'V/out max', 'V/out@1e-5'))
for nm, r in res['arms'].items():
    q5 = r['YatP1e-05']
    print('%-14s %8.0f %7.4f %-12s %-12s %-12s %-12s %-16s %9.3g %9s' % (
        nm, r['EV'], r['Ymax'], '%d/%d%s' % (r['k_all'], round(r['Ymax'] * r['n_attempts']), '' if r['resolved_all'] else '*'),
        fp(r['Y0.05']), fp(r['Y0.03']), fp(r['Y0.02']), '-' if q5 is None else '%.4f (%d)%s' % (q5['A'], q5['k'], '' if q5['resolved'] else '*'),
        r['V_out_Ymax'], '-' if q5 is None else '%.3g' % q5['V_out']))
for cand, lst in pr.items():
    for x in lst:
        print('  %-11s Y=%.4f: lost %d (fail %d), gained %d (fail %d), k %d -> %d, sign p %.2g%s' % (
            cand, x['Y'], x['lost'], x['fail_lost'], x['gained'], x['fail_gained'], x['k_base'], x['k_cand'], x['sign_p'],
            '' if x['resolved'] else ' (beyond decoded range)'))
print('recovered accepted by est [n, failures]:', hist)
print('recovered accepted stopped by E2 [n, fail]:', res['recovered_stopped_by_E2'], ' by E3:', res['recovered_stopped_by_E3'])
