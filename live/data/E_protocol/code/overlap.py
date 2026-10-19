# Marginal loss budget from an abort=0 engine run of a production circuit: joint table of the rejecting events of
# every shot (catalyst preparation, copy flags, catalyst rule, final syndrome, lambda), as the production rules define
# them (post/softcat.py TL2 series, post/softcat_q.py qudit rule, raw final string as in tl2s).
#   python overlap.py <pir> <shots.jsonl> <out.json>
import sys, os, json, collections
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
pir, shots, out = sys.argv[1], sys.argv[2], sys.argv[3]
PROTO = os.path.normpath(os.path.join(os.path.dirname(pir), '..', '..'))
sys.path.insert(0, PROTO)
from post.softcat import CatalystSeries, parse_pir_records
from post.decoders import CatalystFinal
meta = json.load(open(pir[:-4] + '.meta.json'))
tags = {}
for line in open(pir):
    if line.startswith('DET '):
        f = line.split(); tags[int(f[1])] = set(f[2].split(','))
ndet = max(tags) + 1
isprep = np.array([('CPREP' in tags[j]) and ('CAT' in tags[j]) and ('PS' in tags[j]) for j in range(ndet)])
isflag = np.array([('CPF' in tags[j]) or ('FLAG' in tags[j]) for j in range(ndet)])
steane = any(l.startswith('QLINK_CATBLOCK') for l in open(pir))
if steane:
    from post.softcat_q import QuditRule
    qr = QuditRule(pir)
else:
    cser = CatalystSeries(pir); cf = CatalystFinal(meta['meta']['catalyst'])
rows = [json.loads(l) for l in open(shots)]
S = len(rows)
st = collections.Counter(d.get('st') for d in rows)
keep = [d for d in rows if 'fin' in d]
D = np.zeros((len(keep), ndet), dtype=np.uint8)
for i, d in enumerate(keep):
    D[i, d.get('det', [])] = 1
fin = [d['fin'] for d in keep]
cprep = D[:, isprep].any(axis=1)
flag = D[:, isflag].any(axis=1)
nflag = D[:, isflag].sum(axis=1)
if steane:
    catok, M = qr.accept(D, fin)
    lam = np.asarray(qr.lam(M)); syn = np.ones(len(keep), dtype=bool); rule = np.asarray(catok)
else:
    lam, syn = cf.decode(fin, correct=False); lam = np.asarray(lam); syn = np.asarray(syn)
    rule = np.ones(len(keep), dtype=bool)
    for key, ds in cser.series.items():
        if len(ds) >= 2:
            rule &= D[:, ds].sum(axis=1) < 2
tab = collections.Counter()
for a, b, c_, s_, l_ in zip(cprep, flag, rule, syn, lam):
    tab['%d%d%d%d%d' % (a, b, c_, s_, l_)] += 1
res = dict(n=S, status=dict(st), n_fin=len(keep), table=dict(tab),
           key='cprep_fired flag_fired rule_ok syn_ok lam',
           flag_hist=dict(collections.Counter(int(x) for x in nflag)),
           flag_only_hist=dict(collections.Counter(int(x) for x in nflag[(~cprep) & rule & syn & (lam == 1)])))
json.dump(res, open(out, 'w'))
ok = (~cprep) & (~flag) & rule & syn & (lam == 1)
print('n', S, 'fin', len(keep), 'accepted', int(ok.sum()), 'cprep', int(cprep.sum()), 'flag', int(flag.sum()),
      'flag-only', int(((~cprep) & flag & rule & syn & (lam == 1)).sum()), 'cprep-only', int((cprep & ~flag & rule & syn & (lam == 1)).sum()))
