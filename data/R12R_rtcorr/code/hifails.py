"""R12R2: high-score failures of production rows in finished chunks, with prep pattern and rule membership.
    python3 hifails.py <run dir> <pir> <noise> <min dB>"""
import sys, os, glob, json, gzip
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/data/R11Y_yield/code/stack10'); sys.path.insert(0, '@QCAT_ROOT@/data/R11Y_yield/code')
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
import r2i_table as T
from post.soft import pir_det_tags
W, pir, noise, th = sys.argv[1], sys.argv[2], sys.argv[3], float(sys.argv[4])
tags = pir_det_tags(pir); cpi = set(j for j, t in tags.items() if 'CPI' in t); cpiZ = set(j for j in cpi if 'ZS' in tags[j])
catall = set(j for j, t in tags.items() if 'CAT' in t) - cpi
for g in sorted(glob.glob(W.rstrip('/') + 'f/*.r2iG.npz')):
    st = os.path.basename(g)[:-9]
    r = T.load_chunk({'tag': os.path.join(W, st), 'out': g[:-9]}, noise)
    if 'grow_prod' not in r:
        continue
    for arm, ix in (('prod', r['idx_ok']), ('rec', r['pass_rec']['idx'])):
        gr = r['grow_prod'] if arm == 'prod' else r['grow_rec']
        sel = np.flatnonzero((gr['bad1'] > 1e-6) & (gr['k1'] >= th))
        if not len(sel):
            continue
        tg = os.path.join(W, st)
        fh = gzip.open(tg + '.jsonl.gz', 'rt') if os.path.exists(tg + '.jsonl.gz') else open(tg + '.jsonl')
        rows = [l for l in fh if '"st": "aborted"' not in l and '"st":"aborted"' not in l]
        for i in sel:
            d = json.loads(rows[ix[i]]); dets = set(d.get('det', [])); f = dets & cpi
            pig0 = (not (f & cpiZ)) or ((f <= cpiZ) and not (dets & catall))
            print(st[-7:], arm, '%.1f dB' % gr['k1'][i], '1-F %.2f' % gr['bad1'][i], 'prep', sorted(f), 'PIG', not (f & cpiZ), 'PIG0', pig0)
