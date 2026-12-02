"""Reviewer: cheaper first stages than the full gap, tested on the production shots that matter.

Rows per point, as follows:
  miss:   every GARI failure that rule b leaves unflagged;
  flagd:  up to 60 random GARI failures with full gap below 30 dB that rule a flags (the stage must keep these);
  rand:   300 random accepted shots (flag rate and CPU).
Methods: the cheap forced gap of stage1.py (GARI's class and the two single flips) with Tesseract beam B and n index
orders, flag when the gap is below 40 dB, GARI did not converge, or GARI's own class is low confidence; and the same
with a low-confidence other class also flagged ("+low").

    python stagealt.py <noise> <p> <out json>
"""
import glob
import json
import os
import sys
import time

import numpy as np

P72 = '@QCAT_ROOT@/studies/BB/pass72b'
sys.path.insert(0, P72 + '/code')
from mirror72 import JointMirror  # noqa: E402
from tess72 import TessGap, forced_gap, DB  # noqa: E402
import qrule72  # noqa: E402

noise, p, jout = sys.argv[1], sys.argv[2], sys.argv[3]
METHODS = [(2, 1), (2, 4), (4, 1), (4, 2), (8, 1)]
THR = 40.0
ver = json.load(open('out/verify72b.json'))['%s %s' % (noise, p)]
rng = np.random.default_rng(230020 + (0 if noise == 'SD6' else 2) + (0 if p == '0.0005' else 1))
M = JointMirror('%s/pir/p72b_%s_%s.pir' % (P72, noise, p), qrule72.q0(noise, float(p)))
dem = M.dem()
T = {m: TessGap(dem, beam=m[0], nord=m[1], pq=20000) for m in METHODS}
stems = {int(f.split('.s')[-1][:6]): f[:-8] for f in glob.glob('%s/out/prod/p72b.%s.%s.s*.dec.npz' % (P72, noise, p))}
Z = {ch: np.load(st + '.dec.npz') for ch, st in stems.items()}
fl = ver['fail_list']
rows = [('miss', f['chunk'], f['row'], f['full']) for f in fl if not f['fb']]
fg = [f for f in fl if f['fa'] and f['full'] < 30]
for i in rng.choice(len(fg), min(60, len(fg)), replace=False):
    rows.append(('flagd', fg[i]['chunk'], fg[i]['row'], fg[i]['full']))
acc = [(ch, r) for ch in sorted(Z) for r in range(len(Z[ch]['F']))]
for i in rng.choice(len(acc), 300, replace=False):
    rows.append(('rand', acc[i][0], acc[i][1], None))
out = []
t00 = time.time()
for kind, ch, r, full in rows:
    z = Z[ch]
    syn = np.unpackbits(z['syn'], axis=1)[r, :int(z['nd'])]
    chat = int(z['pred'][r, 0]) + 2 * int(z['pred'][r, 1])
    nonconv = bool((z['nconv'][r] == 0).any())
    rec = dict(kind=kind, chunk=ch, row=r, full=full, fail=bool(1 - z['F'][r] > 1e-6), nonconv=nonconv)
    for m in METHODS:
        t0 = time.thread_time()
        W, low, cpu = T[m].class_weights(syn, chat=chat, full=False)
        g = float(forced_gap(W[None, :], np.array([chat]), np.array([np.inf]))[0] * DB)
        own_low = bool(low[chat])
        oth_low = bool(low[chat ^ 1] or low[chat ^ 2])
        fl_ = nonconv or own_low or not (g >= THR)
        rec['%d_%d' % m] = dict(g=round(g, 1), flag=bool(fl_), flag_low=bool(fl_ or oth_low),
                                cpu=round(time.thread_time() - t0, 3))
    out.append(rec)
    if len(out) % 25 == 0:
        print('%d/%d rows, %.0fs' % (len(out), len(rows), time.time() - t00), flush=True)
summ = {}
for m in METHODS:
    k = '%d_%d' % m
    s = {}
    for kind in ('miss', 'flagd', 'rand'):
        rr = [o for o in out if o['kind'] == kind]
        s[kind] = dict(n=len(rr), flagged=sum(o[k]['flag'] for o in rr), flagged_low=sum(o[k]['flag_low'] for o in rr),
                       cpu=float(np.mean([o[k]['cpu'] for o in rr])) if rr else None)
    # misses that matter: full gap below 30 dB
    rr = [o for o in out if o['kind'] == 'miss' and o['full'] < 30]
    s['miss_below30'] = dict(n=len(rr), flagged=sum(o[k]['flag'] for o in rr), flagged_low=sum(o[k]['flag_low'] for o in rr))
    summ[k] = s
json.dump(dict(noise=noise, p=p, summary=summ, rows=out), open(jout, 'w'), indent=1)
print(json.dumps(dict(noise=noise, p=p, summary=summ)), flush=True)
