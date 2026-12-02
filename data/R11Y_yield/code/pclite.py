"""R11Y SD6 'PC-lite': from the PI + PC runs, keep a row with a fired preparation detector only when its preparation
pattern is the PC one (X-check detectors of cycle 1 fired, cycle-2 comparisons silent, no Z-check preparation detector
fired); every other such row counts as a CPREP abort (as in s8f).  Flagged rows stay aborted (no soft flags).
    python3 pclite.py <out hist.json> <run dir> [<stem glob>]"""
import sys, os, json, glob, gzip
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/data/R11Y_yield/code'); sys.path.insert(0, '@QCAT_ROOT@/data/R11Y_yield/code/stack10')
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
import sb
import r2i_table as T
from post.soft import pir_det_tags
outf, W = sys.argv[1], sys.argv[2]
pir = '@QCAT_ROOT@/data/R11Y_yield/pir/s8fP2I/s8frx_SD6_0.0005.pir'
tags = pir_det_tags(pir)
cpi = set(j for j, t in tags.items() if 'CPI' in t)
PCX, PCC = {72, 73, 74, 75}, {76, 77, 78, 79, 80, 81, 82, 83}
bins = {'pass:C': {}, 'grow:ZM+C': {}}
N = 0; V = 0.0; ncp = 0; npa = 0; nrej = 0; nkeep = 0
for g in sorted(glob.glob(W + 'f/*.r2iG.npz')):
    st = os.path.basename(g)[:-len('.r2iG.npz')]
    tag = os.path.join(W, st)
    r = T.load_chunk({'tag': tag, 'out': g[:-len('.r2iG.npz')]}, 'SD6')
    rej = []
    with gzip.open(tag + '.jsonl.gz', 'rt') as fh:
        for pos, l in enumerate(fh):
            d = json.loads(l)
            f = set(d.get('det', [])) & cpi
            if f and not ((f <= PCX) and not (f & PCC)):
                rej.append(pos)
            elif f:
                nkeep += 1
    rej = np.array(rej, dtype=np.int64); nrej += len(rej)
    ko = ~np.isin(r['idx_ok'], rej); kr = ~np.isin(r['pass_rec']['idx'], rej)
    sb.add_shots(bins['pass:C'], r['pass_prod']['key'][ko], r['pass_prod']['bad'][ko], True)
    sb.add_shots(bins['pass:C'], r['pass_rec']['key'][kr], r['pass_rec']['bad'][kr], True)
    sb.add_shots(bins['grow:ZM+C'], -r['grow_prod']['k1'][ko], r['grow_prod']['bad1'][ko], False)
    sb.add_shots(bins['grow:ZM+C'], -r['grow_rec']['k1'][kr], r['grow_rec']['bad1'][kr], False)
    N += r['n_total']; ncp += len(rej); npa += int(ko.sum() + kr.sum())
    V += r['n_total'] * r['vol']['V_attempt_full']
QR = 2282.5 * 241 / 449.0
res = dict(noise='SD6', D=11, W=sb.W, n_chunks=1, n_total=N, n_cprep=ncp, arms={},
           r11y=dict(rule='PC-lite', prep_rows_kept=nkeep, prep_rows_aborted=nrej))
for a, gr in (('pass:C', False), ('grow:ZM+C', True)):
    VV = V + (QR * npa if gr else 0.0)
    res['arms'][a] = dict(n_acc=int(sum(v[0] for v in bins[a].values())), bins=[[int(b), int(v[0]), int(v[1]), float(v[2])] for b, v in sorted(bins[a].items())],
                          V=VV, VR=VV - 0.0, logscale=not gr)
json.dump(res, open(outf, 'w'))
print('attempts', N, 'prep rows kept (PC pattern)', nkeep, 'aborted', nrej)
