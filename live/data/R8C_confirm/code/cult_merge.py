"""Pool cult_hist summaries of one (noise, d1, p) and print Y at P and P at Y after the escape (gap cut, larger gap
first, cuts at bin edges so a bin's failures count as soon as any of its shots is kept), with failure counts, 90%
Poisson upper limits and V/out = EV / Y from R7V's cult_volume.json.
    python cult_merge.py [--json out.json] <summary.json> ..."""
import sys, json
import numpy as np
from scipy.stats import chi2
args = sys.argv[1:]; jout = None
if '--json' in args:
    i = args.index('--json'); jout = args[i + 1]; args = args[:i] + args[i + 2:]
S = [json.load(open(f)) for f in args]
meta = S[0]['meta']
nt = sum(s['n_total'] for s in S)
acc = {}
for s in S:
    assert s['meta'] == meta, (s['meta'], meta)
    for b, n, k, sb in s['bins']:
        e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += sb
bins = sorted(acc, reverse=True)          # larger gap first
n = np.array([acc[b][0] for b in bins], float); k = np.array([acc[b][1] for b in bins], float)
sb = np.array([acc[b][2] for b in bins], float)
N = np.cumsum(n); K = np.cumsum(k); CS = np.cumsum(sb); P = CS / N
ul = lambda kk: 0.5 * chi2.ppf(0.9, 2 * (kk + 1))
try:
    cv = json.load(open('/tmp/claude-0/decstudy/R7V_cultvol/cult_volume.json'))['points']
    key = '%s_d%d_p%g' % (meta['noise'], meta['d1'], meta['p'])
    key = [kk for kk in cv if kk.startswith('%s_d%d_p' % (meta['noise'], meta['d1'])) and abs(float(kk.split('_p')[1]) - meta['p']) < 1e-12][0]
    EV = cv[key]['EV_per_attempt']['total']['ours']
except Exception as e:
    EV = None
out = dict(meta=meta, n_total=nt, n_acc=int(N[-1]), Ymax=float(N[-1] / nt), k_all=int(K[-1]), EV=EV, y_at_p={}, p_at_y={},
           n_files=sum(len(s['files']) for s in S))
for t in (3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7):
    ok = np.flatnonzero(P <= t)
    if len(ok):
        j = ok[-1]
        out['y_at_p'][str(t)] = dict(Y=float(N[j] / nt), n=int(N[j]), k=int(K[j]), P=float(P[j]), P_hi=float(ul(K[j]) / N[j]),
                                     cut_dB=float(bins[j] * S[0]['W']), V_out=(EV / (N[j] / nt)) if EV else None)
for Y in (0.003, 0.01, 0.02, 0.03, 0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.55, 0.6, 0.65, 0.7):
    j = np.searchsorted(N, Y * nt)
    if j < len(N):
        out['p_at_y'][str(Y)] = dict(n=int(N[j]), k=int(K[j]), P=float(CS[j] / N[j]), P_hi=float(ul(K[j]) / N[j]))
print('%s d1=%d p=%g: files %d, attempts %d, Ymax %.4f, k_all %d, EV %s' % (meta['noise'], meta['d1'], meta['p'], out['n_files'], nt,
      out['Ymax'], out['k_all'], ('%.0f' % EV) if EV else '-'))
print('  ' + ' | '.join('Y@%s %.4f (k%d, P_hi %.1e, V/out %s)' % (t, e['Y'], e['k'], e['P_hi'], ('%.0f' % e['V_out']) if e['V_out'] else '-')
                        for t, e in out['y_at_p'].items()))
print('  ' + ' | '.join('P@%s %.2e (k%d)' % (Y, e['P'], e['k']) for Y, e in out['p_at_y'].items()))
if jout:
    json.dump(out, open(jout, 'w'), indent=1)
