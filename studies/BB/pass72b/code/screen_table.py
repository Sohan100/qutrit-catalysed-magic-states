"""Compact table of screening outputs (logs/screen_<tag>.jsonl) for the report.
    python screen_table.py <jsonl> [...]"""
import json
import math
import sys

for fn in sys.argv[1:]:
    for l in open(fn):
        try:
            d = json.loads(l)
        except Exception:
            print('BAD', l[:120])
            continue
        y = d['yield_cat']
        B = -math.log(y) / float(d['p']) if y > 0 else float('inf')
        print('%-14s %-6s %-6s Y=%.4f Beff=%5.0f life %3d ticks %3d zv %d ab %4d tl %4d syn %3d lam %3d win %2d '
              'fail %s/%s' % (d['name'], d['noise'], d['p'], y, B, d['cat_life'], d['ticks_orig'], d['zero_viol'],
                              d['aborted'], d['tl_rej'], d['syn_rej'], d['lam_rej'], d['colz_window_sum'],
                              d.get('dec_fail'), d.get('dec_ok')))
