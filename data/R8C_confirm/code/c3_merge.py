"""R8C3: cultivation reference from c3_hist summaries (one noise, d1, p): ranking larger gap first, cuts at 0.02 dB bin
edges (tie-safe), failures 1 - F > 1e-6, P = mean 1 - F of the kept attempts, Y per attempt (every abort counted),
90% Poisson upper limits (dmc_lib.ul), V/out = EV / Y with EV per attempt from R7V's chunk (R7V's units).
Folded view: Y / (1 - f_inj), f_inj = injection-stage aborts of R7V's chunk.
    python3 c3_merge.py [--finj x] [--json out.json] <summary.json> ..."""
import sys, json
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc')
from dmc_lib import ul
args = sys.argv[1:]; jout = None; finj = None
for key in ('--json', '--finj'):
    if key in args:
        i = args.index(key); v = args[i + 1]; args = args[:i] + args[i + 2:]
        if key == '--json': jout = v
        else: finj = float(v)
S = [json.load(open(f)) for f in args]
meta = S[0]['meta']; nt = sum(s['n_total'] for s in S); acc = {}
EV = next((s['EV'] for s in S if s.get('EV')), None)
for s in S:
    assert s['meta'] == meta
    for b, n, k, sb in s['bins']:
        e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += sb
bins = sorted(acc, reverse=True)
n = np.array([acc[b][0] for b in bins], float); k = np.array([acc[b][1] for b in bins], float)
sb = np.array([acc[b][2] for b in bins], float)
N = np.cumsum(n); K = np.cumsum(k); CS = np.cumsum(sb); P = CS / N
out = dict(meta=meta, n_total=nt, n_acc=int(N[-1]), Ymax=float(N[-1] / nt), k_all=int(K[-1]), EV=EV, f_inj=finj,
           n_files=sum(len(s['files']) for s in S), y_at_p={}, p_at_y={}, minP=None)
j0 = int(np.argmin(P)); out['minP'] = dict(P=float(P[j0]), Y=float(N[j0] / nt), k=int(K[j0]), n=int(N[j0]))
for t in (3e-5, 1e-5, 3e-6, 1e-6, 3e-7):
    ok = np.flatnonzero(P <= t)
    if len(ok):
        j = ok[-1]
        out['y_at_p'][str(t)] = dict(Y=float(N[j] / nt), n=int(N[j]), k=int(K[j]), P=float(P[j]), P_hi=float(ul(K[j]) / N[j]),
                                     cut_dB=float(bins[j] * S[0]['W']), V_out=(EV / (N[j] / nt)) if EV else None,
                                     Y_fold=(float(N[j] / nt / (1 - finj)) if finj is not None else None))
for Y in (0.001, 0.002, 0.005, 0.01, 0.02, 0.03, 0.04, 0.05, 0.06, 0.08, 0.1, 0.12, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45,
          0.5, 0.55, 0.6, 0.65, 0.7):
    j = np.searchsorted(N, Y * nt)
    if j < len(N):
        out['p_at_y'][str(Y)] = dict(Y=float(N[j] / nt), n=int(N[j]), k=int(K[j]), P=float(CS[j] / N[j]), P_hi=float(ul(K[j]) / N[j]))
print('%s d1=%d p=%g: files %d, attempts %d, Ymax %.4f, k_all %d, EV %s, min P %.2e at Y %.4f (k%d)' % (
    meta['noise'], meta['d1'], meta['p'], out['n_files'], nt, out['Ymax'], out['k_all'], ('%.0f' % EV) if EV else '-',
    out['minP']['P'], out['minP']['Y'], out['minP']['k']))
for t, e in out['y_at_p'].items():
    print('  Y@%-6s %.4f (k%d, n %d, P %.2e, P_hi %.1e, V/out %s, fold %s)' % (t, e['Y'], e['k'], e['n'], e['P'], e['P_hi'],
          ('%.0f' % e['V_out']) if e['V_out'] else '-', ('%.4f' % e['Y_fold']) if e['Y_fold'] else '-'))
if jout:
    json.dump(out, open(jout, 'w'), indent=1)
