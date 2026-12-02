"""Loss budget of the set-2b pass per chunk, in the order the rules act: aborts at a catalyst-preparation detector,
aborts at a copy-flag detector (both PS, abort=1), then lambda != 1, a nonzero final catalyst syndrome, the TL2
catalyst rule, and finally the production light-shot rule on the OK rows (strict).  Writes budget.csv.
    python budget.py
"""
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *  # noqa

lines = ['noise,p,N,abort_catprep,abort_copyflag,lambda_ne_1,final_syndrome,tl2,ok,light_shot_rejects,strict_accepted']
for f in sorted(glob.glob(OUT + '/*.base.npz')):
    tag = os.path.basename(f)[:-len('.base.npz')]
    seed = int(tag.split('.s')[-1])
    if seed >= 170010:
        continue
    noise = tag.split('.')[1]
    p = float('.'.join(tag.split('.')[2:4]))
    pir = pir_path('s2k', noise, p)
    eng = json.load(open('%s/%s.engine.json' % (OUT, tag)))['agg']
    N = eng['shots']
    wmeta = json.load(open(pir[:-4] + '.meta.json'))
    det_tick = wmeta['det_tick']
    tags = {}
    for line in open(pir):
        if line.startswith('DET '):
            fl = line.split()
            tags[int(fl[1])] = set(fl[2].split(','))
    kind_of_tick = {}
    for d, tg in tags.items():
        if 'PS' in tg:
            kind_of_tick.setdefault(int(det_tick[d]), set()).add('prep' if 'CPREP' in tg else 'flag')
    ab = {'prep': 0, 'flag': 0, '?': 0}
    for t, n in eng['abort_hist'].items():
        k = kind_of_tick.get(int(t), {'?'})
        ab[sorted(k)[0] if len(k) == 1 else '?'] += n
    P = Pass(pir, q_for(p))
    sh = P.load('%s/%s.jsonl' % (OUT, tag))
    lam_bad = sh['lam'] != 1
    syn_bad = ~lam_bad & ~sh['syn0']
    tl2_bad = ~lam_bad & sh['syn0'] & ~sh['tl2']
    ok = sh['ok']
    assert ok.sum() == (~lam_bad & sh['syn0'] & sh['tl2'] & ~sh['ps_fired']).sum()
    pf = '%s/%s.jsonl.bb6.npz' % (OUT, tag)
    light = ''
    strict = ''
    if os.path.exists(pf):
        z = np.load(pf)
        K = len(z['idx'])
        cap = int(z['cap']) if 'cap' in z.files else 0
        frac = K / ok.sum()
        lt = (np.min(z['wX'], axis=1) <= 20) & (np.min(z['wZ'], axis=1) <= 20)
        light = '%.4f' % ((~lt).sum() / (cap or N))
        strict = '%.4f' % (lt.sum() / (cap or N))
    vals = [ab['prep'] / N, ab['flag'] / N, lam_bad.sum() / N, syn_bad.sum() / N, tl2_bad.sum() / N, ok.sum() / N]
    print('%s: N %d  abort prep %.4f  abort copy flag %.4f  lambda %.4f  final syndrome %.4f  TL2 %.4f  '
          'OK %.4f  (unmapped aborts %d)  light-shot rejects %s  strict %s' % (tag, N, *vals, ab['?'], light, strict))
    lines.append('%s,%g,%d,%s,%s,%s' % (noise, p, N, ','.join('%.4f' % v for v in vals), light, strict))
open(SOFT2 + '/budget.csv', 'w').write('\n'.join(lines) + '\n')
