"""R8C3 scoreboard at one (noise, p): ours (hist8 summaries, arm grow:ZM+C) against cultivation d1 = 3 and d1 = 5
(c3_hist summaries).  Per attempt (every abort counted), tie-safe cuts at bin edges, failures 1 - F > 1e-6, 90%
Poisson limits (dmc_lib.ul), V/out in R7V's units.  Second view: restart-folded (ours n_total - n_cprep, cultivation
Y / (1 - f_inj)).  P at matched yield: each side's cut at the first bin edge holding Y x attempts, with a conditional
binomial test of the failure counts (one-sided, H1: ours fails less often).
    python3 score8c.py --ours h1.json,h2.json,... --c3 c3.json[,..] --c5 c5.json[,..] --finj3 x --finj5 x [--json out]"""
import sys, json
import numpy as np
from scipy.stats import binom
sys.path.insert(0, '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc')
from dmc_lib import ul
a = sys.argv[1:]; opt = {}
while a:
    opt[a[0][2:]] = a[1]; a = a[2:]
TG = (1e-5, 3e-6, 1e-6)

def curve_ours(fs, arm='grow:ZM+C'):
    S = [json.load(open(f)) for f in fs]; acc = {}
    nt = sum(s['n_total'] for s in S); ncp = sum(s['n_cprep'] for s in S); V = sum(s['arms'][arm]['V'] for s in S)
    VR = sum(s['arms'][arm]['VR'] for s in S)
    for s in S:
        for b, n, k, sb in s['arms'][arm]['bins']:
            e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += sb
    bins = sorted(acc)
    return dict(nt=nt, ncp=ncp, V=V, VR=VR + 206.0 * ncp, bins=bins, W=S[0]['W'], nch=len(S),
                n=np.array([acc[b][0] for b in bins], float), k=np.array([acc[b][1] for b in bins], float),
                sb=np.array([acc[b][2] for b in bins], float))

def curve_cult(fs):
    S = [json.load(open(f)) for f in fs]; acc = {}
    nt = sum(s['n_total'] for s in S); EV = next((s['EV'] for s in S if s.get('EV')), None)
    for s in S:
        for b, n, k, sb in s['bins']:
            e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += sb
    bins = sorted(acc, reverse=True)
    return dict(nt=nt, EV=EV, V=EV * nt if EV else None, bins=bins, W=S[0]['W'], nfiles=sum(len(s['files']) for s in S),
                n=np.array([acc[b][0] for b in bins], float), k=np.array([acc[b][1] for b in bins], float),
                sb=np.array([acc[b][2] for b in bins], float))

def table(c):
    N = np.cumsum(c['n']); K = np.cumsum(c['k']); P = np.cumsum(c['sb']) / N
    r = dict(n_total=c['nt'], Ymax=float(N[-1] / c['nt']), k_all=int(K[-1]), y_at_p={})
    for t in TG:
        ok = np.flatnonzero(P <= t)
        if len(ok):
            j = ok[-1]
            r['y_at_p'][str(t)] = dict(Y=float(N[j] / c['nt']), n=int(N[j]), k=int(K[j]), P=float(P[j]), P_hi=float(ul(K[j]) / N[j]),
                                       Vout=(c['V'] / N[j]) if c['V'] else None, cut=float(c['bins'][j] * c['W']))
    j = int(np.argmin(P)); r['minP'] = dict(P=float(P[j]), Y=float(N[j] / c['nt']), k=int(K[j]), n=int(N[j]))
    return r, N, K, P

def at_yield(N, K, P, nt, Y):
    j = int(np.searchsorted(N, Y * nt))
    if j >= len(N): return None
    return dict(Y=float(N[j] / nt), n=int(N[j]), k=int(K[j]), P=float(P[j]), P_hi=float(ul(K[j]) / N[j]))

def btest(k1, n1, k2, n2):
    """one-sided p of k1 or fewer failures of ours given k1 + k2, rates equal"""
    m = k1 + k2
    return float(binom.cdf(k1, m, n1 / (n1 + n2))) if m else 1.0

out = {}
co = curve_ours(opt['ours'].split(','))
ro, No, Ko, Po = table(co)
ro.update(n_cprep=co['ncp'], f_cprep=co['ncp'] / co['nt'], n_chunks=co['nch'])
ro['restart'] = {t: dict(Y=e['n'] / (co['nt'] - co['ncp']), Vout=co['VR'] / e['n']) for t, e in ro['y_at_p'].items()}
out['ours'] = ro
print('ours: chunks %d, attempts %.3gM, f_cprep %.4f, Ymax %.4f, k_all %d, min P %.2e at Y %.4f (k%d)' % (
    co['nch'], co['nt'] / 1e6, ro['f_cprep'], ro['Ymax'], ro['k_all'], ro['minP']['P'], ro['minP']['Y'], ro['minP']['k']))
for t, e in ro['y_at_p'].items():
    print('   Y@%-6s %.4f (k%d of %d, P %.2e, P90 %.1e, V/out %.0f) restart %.4f (V/out %.0f)' % (
        t, e['Y'], e['k'], e['n'], e['P'], e['P_hi'], e['Vout'], ro['restart'][t]['Y'], ro['restart'][t]['Vout']))
for tag in ('c3', 'c5'):
    if tag not in opt: continue
    cc = curve_cult(opt[tag].split(','))
    rc, Nc, Kc, Pc = table(cc)
    fi = float(opt.get('finj' + tag[1], 'nan'))
    rc.update(nfiles=cc['nfiles'], EV=cc['EV'], f_inj=fi)
    for t, e in rc['y_at_p'].items():
        e['Y_fold'] = e['Y'] / (1 - fi)
    print('cult d1=%s: files %d, attempts %.3gM, Ymax %.4f, k_all %d, EV %.0f, min P %.2e at Y %.4f (k%d)' % (
        tag[1], cc['nfiles'], cc['nt'] / 1e6, rc['Ymax'], rc['k_all'], cc['EV'] or 0, rc['minP']['P'], rc['minP']['Y'], rc['minP']['k']))
    for t, e in rc['y_at_p'].items():
        print('   Y@%-6s %.4f (k%d of %d, P %.2e, P90 %.1e, V/out %.0f) folded %.4f' % (t, e['Y'], e['k'], e['n'], e['P'], e['P_hi'],
              e['Vout'] or 0, e['Y_fold']))
    # matched yield: at the other side's Y@t and on a grid
    mt = []
    ys = sorted(set([round(e['Y'], 4) for e in rc['y_at_p'].values()] + [round(e['Y'], 4) for e in ro['y_at_p'].values()]
                    + [round(rc['minP']['Y'], 4)] + [float(x) for x in opt.get('grid', '').split(',') if x]))
    for Y in ys:
        a_ = at_yield(No, Ko, Po, co['nt'], Y); b_ = at_yield(Nc, Kc, Pc, cc['nt'], Y)
        if a_ is None or b_ is None: continue
        pv = btest(a_['k'], a_['n'], b_['k'], b_['n'])
        mt.append(dict(Y=Y, ours=a_, cult=b_, p_one=pv))
        print('   at Y %.4f: ours P %.2e (k%d of %d, P90 %.1e) | cult P %.2e (k%d of %d, P90 %.1e) | p(ours<=) %.3g' % (
            Y, a_['P'], a_['k'], a_['n'], a_['P_hi'], b_['P'], b_['k'], b_['n'], b_['P_hi'], pv))
    rc['matched'] = mt
    out['cult_d' + tag[1]] = rc
if 'json' in opt:
    json.dump(out, open(opt['json'], 'w'), indent=1)
