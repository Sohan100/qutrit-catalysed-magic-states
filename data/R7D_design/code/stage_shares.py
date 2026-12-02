"""Stage shares of all attempts for chunks of the compact designs (campaign rx chunks or R7D candidate chunks):
engine aborts by stage (CPREP, CPF, FLAG), then among completed attempts: lambda != 1, nonzero final syndrome, TL2,
production-accepted, C-recovered.   python stage_shares.py <pir> <stem> [<stem> ...]   (laptop sandbox or cloud)"""
import sys, os, json, gzip, collections
import numpy as np
for p in ('@QCAT_ROOT@/root/home/claude/work/protosim', os.path.expanduser('~/mnt/qcat/root/home/claude/work/protosim'), '@QCAT_ROOT@/root/home/claude/work/protosim'):
    if os.path.isdir(p):
        sys.path.insert(0, p); break
from post.softcat import CatalystSeries
pir = sys.argv[1]
meta = json.load(open(pir[:-4] + '.meta.json'))
cs = CatalystSeries(pir)
tick_stage = collections.defaultdict(set)
for t, g in zip(meta['det_tick'], meta['det_tags']):
    if 'PS' in g:
        for s in ('CPREP', 'CPF', 'FLAG'):
            if s in g:
                tick_stage[t].add(s)
tot = collections.Counter()
for stem in sys.argv[2:]:
    eng = json.load(open(stem + '.engine.json'))['agg']
    tot['n'] += eng['shots']
    for t, c in eng['abort_hist'].items():
        st = '+'.join(sorted(tick_stage.get(int(t), {'other'})))
        tot['abort:' + st] += c
    f = stem + '.jsonl.gz' if os.path.exists(stem + '.jsonl.gz') else stem + '.jsonl'
    op = gzip.open if f.endswith('.gz') else open
    rows = []
    with op(f, 'rt') as fh:
        for line in fh:
            d = json.loads(line)
            if d.get('st') not in ('accepted', 'completed') or 'fin' not in d:
                continue
            rows.append((d['det'], d['lam'], d['fs0']))
    D = np.zeros((len(rows), cs.ndet), dtype=np.uint8)
    for i, (det, _, _) in enumerate(rows):
        D[i, det] = 1
    lam = np.array([r[1] for r in rows]); fs0 = np.array([r[2] for r in rows])
    tl2 = cs.accept_matrix2(D)
    ps = np.zeros(cs.ndet, bool)
    for j, g in enumerate(meta['det_tags']):
        if 'PS' in g:
            ps[j] = True
    psok = ~D[:, ps[:D.shape[1]]].any(axis=1)
    tot['completed'] += len(rows)
    tot['rej:lambda'] += int((psok & (lam != 1)).sum())
    tot['rej:finalsyn'] += int((psok & (lam == 1) & (fs0 != 1)).sum())
    tot['rej:TL2'] += int((psok & (lam == 1) & (fs0 == 1) & ~tl2).sum())
    tot['acc:prod'] += int((psok & (lam == 1) & (fs0 == 1) & tl2).sum())
    cz = stem + '.r2iC.npz'
    if os.path.exists(cz):
        z = np.load(cz)
        tot['rec:C'] += len(z['idx_rec']) if 'idx_rec' in z.files else 0
n = tot['n']
print(json.dumps({k: (v, round(v / n, 4)) for k, v in sorted(tot.items())}))
