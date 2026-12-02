"""Merge hist8 summaries and print P(Y) and Y at P (plain and with the catalyst restart), with qudit-rounds per output.
Failures 1 - F > 1e-6, P = mean infidelity of the accepted shots ranked by score.  Cuts are taken at bin edges only,
so the failures of a bin count as soon as any shot of that bin is kept (conservative, bins 0.02 wide).
    python merge8.py [--vwait 206] [--json out.json] [--arms a,b] <summary.json> ...
Restart (R7D restart7.py): attempts n_total - n_cprep, volume VR + n_cprep * vwait."""
import sys, json
import numpy as np
from scipy.stats import chi2
args = sys.argv[1:]
vwait = 206.0; jout = None; arms_sel = None
for key in ('--vwait', '--json', '--arms'):
    if key in args:
        i = args.index(key); v = args[i + 1]; args = args[:i] + args[i + 2:]
        if key == '--vwait':
            vwait = float(v)
        elif key == '--json':
            jout = v
        else:
            arms_sel = v.split(',')
S = [json.load(open(f)) for f in args]
nt = sum(s['n_total'] for s in S); ncp = sum(s['n_cprep'] for s in S)
FAIL = 1e-6
YGRID = (0.05, 0.1, 0.15, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5)
PGRID = (1e-5, 3e-6, 1e-6, 3e-7)
ul = lambda k: 0.5 * chi2.ppf(0.9, 2 * (k + 1))
out = dict(n_total=nt, n_cprep=ncp, f_cprep=ncp / nt, n_chunks=sum(s['n_chunks'] for s in S), arms={})
for name in S[0]['arms']:
    if arms_sel and name not in arms_sel:
        continue
    acc = {}
    V = VR = 0.0; okV = True
    for s in S:
        a = s['arms'][name]
        for b, n, k, sb in a['bins']:
            e = acc.setdefault(b, [0, 0, 0.0])
            e[0] += n; e[1] += k; e[2] += sb
        if a['V'] is None or a['VR'] is None:
            okV = False
        else:
            V += a['V']; VR += a['VR']
    bins = sorted(acc)
    n = np.array([acc[b][0] for b in bins], float); k = np.array([acc[b][1] for b in bins], float)
    sb = np.array([acc[b][2] for b in bins], float)
    N = np.cumsum(n); K = np.cumsum(k); CS = np.cumsum(sb)
    res = {}
    for kind, att, vol in (('plain', nt, V), ('restart', nt - ncp, VR + ncp * vwait)):
        r = dict(n_total=att, Ymax=float(N[-1] / att), k_all=int(K[-1]), y_at_p={}, p_at_y={})
        P = CS / N
        for t in PGRID:
            ok = np.flatnonzero(P <= t)
            if len(ok):
                j = ok[-1]
                r['y_at_p'][str(t)] = dict(Y=float(N[j] / att), n=int(N[j]), k=int(K[j]), P=float(P[j]),
                                           P_hi=float(ul(int(K[j])) / N[j]), qr=(vol / N[j]) if okV else None)
        for Y in YGRID:
            j = np.searchsorted(N, Y * att)
            if j < len(N):
                r['p_at_y'][str(Y)] = dict(n=int(N[j]), k=int(K[j]), P=float(CS[j] / N[j]), P_hi=float(ul(int(K[j])) / N[j]))
        res[kind] = r
    out['arms'][name] = res
    for kind in ('plain', 'restart'):
        r = res[kind]
        cells = ' | '.join('Y@%s %.4f (k%d, qr %s)' % (t, e['Y'], e['k'], ('%.0f' % e['qr']) if e['qr'] else '-')
                           for t, e in r['y_at_p'].items())
        print('%-10s %-8s N %.3gM Ymax %.4f k_all %d | %s' % (name, kind, r['n_total'] / 1e6, r['Ymax'], r['k_all'], cells))
print('chunks %d, attempts %d, f_cprep %.4f' % (out['n_chunks'], nt, ncp / nt))
if jout:
    json.dump(out, open(jout, 'w'), indent=1)
