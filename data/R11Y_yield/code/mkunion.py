"""R11Y soft copy flags: union record = base rows (unflagged, as the abort=1 run) + flagged rows that pass the flagged-
shot rule, with their CPF detector bits cleared (the decoders never see the flags; the rule decides acceptance).
    python3 mkunion.py <pir> <base jsonl[.gz]> <flag jsonl[.gz]> <n_total> <out tag> [rule]
rule: SF1 (default) = production rule (TL2 + zero final syndrome + raw lambda 1); the SF0 subset (every catalyst
detector silent) is marked in <out tag>.added.json.  Writes <out tag>.jsonl, <out tag>.engine.json (aborted = the
flagged rows that fail the rule, abort tick 156), <out tag>.added.json."""
import sys, json, gzip
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.soft import pir_det_tags
from post.softcat import CatalystSeries
from post.decoders import CatalystFinal
pir, base, flag, nt, out = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
rule = sys.argv[6] if len(sys.argv) > 6 else 'SF1'
tags = pir_det_tags(pir); nd = max(tags) + 1
cpf = set(j for j in range(nd) if 'CPF' in tags[j] or ('FLAG' in tags[j] and 'PS' in tags[j]))
cat = np.array([j for j in range(nd) if 'CAT' in tags[j]])
pf = np.array([j for j in range(nd) if 'CAT' in tags[j] and ('PASS' in tags[j] or 'FINAL' in tags[j])])
cser = CatalystSeries(pir)
cf = CatalystFinal(json.load(open(pir[:-4] + '.meta.json'))['meta']['catalyst'])
op = lambda p: gzip.open(p, 'rt') if p.endswith('.gz') else open(p)
nb = 0
with open(out + '.jsonl', 'w') as fo:
    for l in op(base):
        d = json.loads(l)
        if d.get('st') in ('accepted', 'completed') and 'fin' in d:
            assert not (cpf & set(d.get('det', [])))
            fo.write(l); nb += 1
    rows = [json.loads(l) for l in op(flag)]
    D = np.zeros((len(rows), nd), np.uint8)
    for i, d in enumerate(rows):
        D[i, d.get('det', [])] = 1
    lam, syn0 = cf.decode([d['fin'] for d in rows], correct=False)
    prod = cser.accept_matrix2(D) & syn0 & (lam == 1)
    sil = ~D[:, cat].any(axis=1)
    pfs = ~D[:, pf].any(axis=1)
    keep = prod if rule == 'SF1' else (prod & pfs if rule == 'SFp' else prod & sil)
    added = []
    for i in np.flatnonzero(keep):
        d = rows[i]
        nflag = len(cpf & set(d['det']))
        d['det'] = [j for j in d['det'] if j not in cpf]
        d['r11y_flags'] = nflag
        fo.write(json.dumps(d) + '\n')
        added.append(dict(pos=nb + len(added), s=d['s'], silent=bool(sil[i]), pfsilent=bool(pfs[i]), nflag=nflag))
eng = json.load(open(base.replace('.jsonl.gz', '.engine.json').replace('.jsonl', '.engine.json')))
a = eng['agg']
nab = nt - nb - len(added)
a['counts']['aborted'] = int(nab); a['abort_hist'] = {'156': int(nab)}
a['counts']['completed'] = nb + len(added) - a['counts']['accepted']
a['r11y_union'] = dict(base=nb, flagged=len(rows), added=len(added), silent=int(sum(x['silent'] for x in added)), rule=rule)
json.dump(eng, open(out + '.engine.json', 'w'))
json.dump(dict(added=added, base=nb, flagged=len(rows)), open(out + '.added.json', 'w'))
print('base', nb, 'flagged', len(rows), 'added', len(added), 'silent', int(sum(x['silent'] for x in added)))
