"""R12R2: 'mixed' guard for RC rows: an RC row is risky when a catalyst Z-check detector fires at the RC cycle or the
next pass cycle (an X-type error next to the corrected Z error).  Reports, for a check or run tag, the RC failures
caught and the RC rows removed.   python3 mixguard.py <pir> <tag> [growth stem]"""
import sys, json, os, glob
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim'); sys.path.insert(0, '@QCAT_ROOT@/data/R11Y_yield/code/stack10')
from post.softcat import parse_pir_records
from post.soft import pir_det_tags
pir, T = sys.argv[1], sys.argv[2]
recs, cat_data, dets = parse_pir_records(pir)
tags = pir_det_tags(pir)
rtick = {r: v[0] for r, v in recs.items()}
# RC slot ticks from the RTDEC lines
tick = -1; rc_t = {}
for line in open(pir):
    if line.startswith('TICK'):
        tick += 1
    elif line.startswith('RTDEC LUT3') and int(line.split()[2]) >= 950:
        rc_t[int(line.split()[2])] = tick
xs = sorted(set(v[0] for r, v in recs.items() if v[4] is not None and v[4][0] == 'X'))
# Z-check detector -> tick of its newest record
zt = {}
for line in open(pir):
    t = line.split()
    if t and t[0] == 'DET' and 'CAT' in t[2] and 'ZS' in t[2]:
        rr = [int(x.split(':')[1]) for x in t[4:] if ':' in x]
        zt[int(t[1])] = max(rtick[r] for r in rr)
def risky(d):
    if 'rt' not in d:
        return False
    zf = [zt[j] for j in d.get('det', []) if j in zt]
    for i, v in d['rt']:
        if i < 950 or not v:
            continue
        T0 = rc_t[i]; nxt = [x for x in xs if x > T0]; T1 = nxt[0] if nxt else 10 ** 9
        if any(T0 - 3 <= z <= T1 for z in zf):
            return True
    return False
rows = [l for l in open(T + '.jsonl').read().split('\n') if l and '"st": "aborted"' not in l and '"st":"aborted"' not in l]
c = np.load(T + '.r2iC.npz'); idx = c['idx_ok']
z = np.load(T + '.rcest.npz'); act = z['act']
nr = int(act.sum()); rk = np.array([risky(json.loads(rows[p])) if a else False for p, a in zip(idx, act)])
print('RC rows', nr, 'risky', int(rk.sum()))
F = T + '.fails.json'
if os.path.exists(F):
    fl = json.load(open(F))['fails']
    for f in fl:
        if f.get('kind') == 'C' or not f.get('rc'):
            continue
        sc = max(f['pass_db'], f.get('grow_db') or 0)
        if sc >= 25:
            print('RC failure %.1f dB risky=%s' % (sc, bool(rk[f['row']])))
