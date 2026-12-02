"""R12R: streaming SF0 extraction from a large pair-test record (strat k=2, abort=0): the first <nbase> unflagged rows
(for the transient fit) and every SF0 row (copy flag fired, every catalyst detector silent, zero final syndrome, raw
lambda 1), flag bits cleared.  Writes <out>.jsonl, <out>.added.json, <out>.engine.json.
    python3 sf0stream.py <pir> <raw.jsonl.gz> <out tag> <n_total> [nbase 150000]"""
import sys, json, gzip
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.soft import pir_det_tags
from post.decoders import CatalystFinal
pir, raw, out, nt = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
nbase = int(sys.argv[5]) if len(sys.argv) > 5 else 150000
tags = pir_det_tags(pir)
cpf = set(j for j in tags if 'CPF' in tags[j] or ('FLAG' in tags[j] and 'PS' in tags[j]))
cat = set(j for j in tags if 'CAT' in tags[j])
cf = CatalystFinal(json.load(open(pir[:-4] + '.meta.json'))['meta']['catalyst'])
nb = 0; added = []; nflag = 0
with open(out + '.jsonl', 'w') as fo:
    base_lines = []
    sf0 = []
    for l in gzip.open(raw, 'rt'):
        d = json.loads(l)
        if d.get('st') not in ('accepted', 'completed') or 'fin' not in d:
            continue
        dets = set(d.get('det', []))
        if not (dets & cpf):
            if nb < nbase:
                fo.write(l); nb += 1
            continue
        nflag += 1
        if dets & cat:
            continue
        lam, syn0 = cf.decode([d['fin']], correct=False)
        if not (syn0[0] and lam[0] == 1):
            continue
        d['r11y_flags'] = len(dets & cpf)
        d['det'] = [j for j in d['det'] if j not in cpf]
        sf0.append(d)
    for d in sf0:
        fo.write(json.dumps(d) + '\n')
        added.append(dict(pos=nb + len(added), s=d['s'], silent=True, pfsilent=True, nflag=d['r11y_flags']))
json.dump(dict(added=added, base=nb, flagged=nflag), open(out + '.added.json', 'w'))
json.dump({'agg': {'shots': nt, 'counts': {'accepted': 0, 'completed': nb + len(added), 'aborted': nt - nb - len(added)},
                   'abort_hist': {'156': nt - nb - len(added)}}}, open(out + '.engine.json', 'w'))
print('base kept', nb, 'flagged', nflag, 'SF0 rows', len(added))
