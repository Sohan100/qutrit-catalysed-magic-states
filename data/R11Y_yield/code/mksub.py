"""R11Y check runs of PC (+ SF0) on a full rows file (census or pairs): union = unflagged rows + flagged rows kept by SF0
(flag bits cleared); subset = rows where the preparation correction acted (both preparation cycles show the same nonzero
X-check syndrome: CPI 72-75 fired, 77/79/80/82 silent) and the kept flagged rows.
    python3 mksub.py <pir> <rows jsonl> <n_total> <out tag>"""
import sys, json, gzip
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.soft import pir_det_tags
from post.softcat import CatalystSeries
from post.decoders import CatalystFinal
pir, src, nt, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4]
mode = sys.argv[5] if len(sys.argv) > 5 else 'pc'
cpi = set(j for j in range(max(pir_det_tags(pir)) + 1) if 'CPI' in pir_det_tags(pir)[j])
tags = pir_det_tags(pir); nd = max(tags) + 1
flag = set(j for j in range(nd) if 'CPF' in tags[j] or 'FLAG' in tags[j])
cat = set(j for j in range(nd) if 'CAT' in tags[j])
pfset = set(j for j in range(nd) if 'CAT' in tags[j] and ('PASS' in tags[j] or 'FINAL' in tags[j]))
cser = CatalystSeries(pir)
cf = CatalystFinal(json.load(open(pir[:-4] + '.meta.json'))['meta']['catalyst'])
op = gzip.open(src, 'rt') if src.endswith('.gz') else open(src)
sub = []; n = 0; nfl = 0; npc = 0
with open(out + '.jsonl', 'w') as fo:
    for l in op:
        d = json.loads(l)
        if not (d.get('st') in ('accepted', 'completed') and 'fin' in d):
            continue
        dets = set(d.get('det', []))
        pc = bool(dets & {72, 73, 74, 75}) and not (dets & {77, 79, 80, 82})
        if mode.startswith('cpi'):
            pc = bool(dets & cpi)        # SD6 PI: every row with a fired preparation detector (was a CPREP abort)
        if dets & flag:
            nfl += 1
            if dets & (pfset if mode.endswith('p') else cat):
                continue
            if mode.endswith('p') and not (dets & cat):
                continue                  # SFp check: only the rows SF0 does not keep (a preparation detector fired)
            D = np.zeros((1, nd), np.uint8); D[0, list(dets)] = 1
            lam, syn0 = cf.decode([d['fin']], correct=False)
            if not (cser.accept_matrix2(D)[0] and syn0[0] and lam[0] == 1):
                continue
            d['det'] = [j for j in d['det'] if j not in flag]
            fo.write(json.dumps(d) + '\n'); sub.append(dict(pos=n, s=d['s'], kind='flag', silent=not mode.endswith('p'))); n += 1
            continue
        fo.write(l if l.endswith('\n') else l + '\n')
        if pc and not mode.endswith('p'):
            sub.append(dict(pos=n, s=d['s'], kind='changed')); npc += 1
        n += 1
json.dump(dict(added=sub), open(out + '.added.json', 'w'))
json.dump({'agg': {'shots': nt, 'counts': {'completed': n, 'aborted': nt - n}, 'abort_hist': {}}}, open(out + '.engine.json', 'w'))
print('rows', n, 'flagged', nfl, 'kept flagged', len(sub) - npc, 'pc rows', npc)
