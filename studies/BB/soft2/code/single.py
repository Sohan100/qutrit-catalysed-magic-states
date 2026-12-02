"""Single-fault test of the soft decoders on the exact engine (protosim `single` mode).

Every main location of the pass PIR times every Pauli of its channel (qubit and qutrit faults alike), one fault per
shot, abort=1, dump=1.  A fault passes if the shot is rejected (aborted, catalyst rules, lambda != 1, or score above
the cut) or accepted with 1 - F <= 1e-6 after the decoder's correction.  We check every decoder at its loosest cut
(every finite score accepted, the hardest case) and at its cuts for P <= 1e-5, 3e-6, 1e-6 on the production chunk of
the same PIR (results.json).  The production rule (strict) uses post/bbpass.py.
    python single.py <noise> <p> <dec1,dec2,...> [prod]
Writes out/single.<noise>.<p>.npz and prints the counts.
"""
import json
import os
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *  # noqa
from common import _pstr  # noqa
import decoders as DEC  # noqa

noise, p = sys.argv[1], float(sys.argv[2])
names = [x for x in sys.argv[3].split(',') if x]
do_prod = len(sys.argv) > 4 and sys.argv[4] == 'prod'
pir = pir_path('s2k', noise, p)
stem = '%s/single.%s.%s' % (OUT, noise, _pstr(p))
raw = stem + '.raw.jsonl'
if not os.path.exists(stem + '.engine.json'):
    t0 = time.time()
    with open(stem + '.engine.json', 'w') as fh:
        subprocess.run([PROTOSIM + '/engine/protosim', pir, 'single', 'samples=1', 'dump=1', 'abort=1', 'out=' + raw],
                       cwd=PROTOSIM, stdout=fh, check=True)
    print('engine single mode %.0fs' % (time.time() - t0), flush=True)
print(open(stem + '.engine.json').read().strip())
shots = stem + '.shots.jsonl'
if not os.path.exists(shots):
    meta = []
    with open(raw) as fi, open(shots, 'w') as fo:
        for line in fi:
            # the engine's dump rows lack the closing brace of the outer object
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                d = json.loads(line.rstrip() + '}')
            fo.write(json.dumps(d['shot']) + '\n')
            meta.append((d['loc'], d['k'], d['tick'], d['op'], d['p'][0], d['p'][1], d['p'][2], d['p'][3]))
    np.save(stem + '.faults.npy', np.array([m[:3] + m[4:] for m in meta], dtype=np.int64))
    with open(stem + '.ops.txt', 'w') as fh:
        fh.write('\n'.join(m[3] for m in meta) + '\n')
P = Pass(pir, q_for(p))
sh = P.load(shots)
nf = sh['rows']
st_rows = [json.loads(l).get('st') for l in open(shots)]
nkept = sh['D'].shape[0]
ok = sh['ok']
idx = np.flatnonzero(ok)
print('faults %d, completed or accepted rows %d, OK under the catalyst rules %d' % (nf, nkept, len(idx)), flush=True)
a0, b0 = P.obs_frame(sh, idx)
synd = {s: P.syndromes(s, sh['D'][idx]) for s in 'XZ'}
psi = sh['psi'][idx]
res = dict(idx=idx, a0=a0, b0=b0, n_faults=nf, n_kept=nkept, F_raw=fidelity(psi, a0, b0))
for name in names:
    pr = {}
    for s in 'XZ':
        dec = DEC.get(name)
        pred, gap = dec(P.dem_matrix(s), P.prob[s]['p'], synd[s])
        pr[s] = (pred, gap)
    F = fidelity(psi, a0 ^ pr['X'][0], b0 ^ pr['Z'][0])
    res['F_' + name] = F
    res['est_' + name] = est_of(name, pr['X'][1], pr['Z'][1])
    print('%s: decoded, wrong %d of %d' % (name, (1 - F > FAIL).sum(), len(F)), flush=True)
if do_prod:
    from post.bbpass import BBPass
    B = BBPass(pir, lam_q=q_for(p), table_dir=SOFT2 + '/tables', verbose=False)
    W = {}
    Zs = {}
    for s in 'XZ':
        syn = P.A.syndromes(s, sh['D'][idx])[:, P.A.dec[s].keep]
        W[s], Zs[s] = B.decode_sector(s, syn, check=0.0, rng=None, skip_w=30.0)
    pw = {}
    pred = {}
    for s in 'XZ':
        zmax = np.maximum(Zs[s][:, 0], Zs[s][:, 1])
        zmin = np.minimum(Zs[s][:, 0], Zs[s][:, 1])
        pw[s] = np.exp(zmin - zmax) / (1 + np.exp(zmin - zmax))
        pred[s] = (Zs[s][:, 1] > Zs[s][:, 0]).astype(np.uint8)
    F = fidelity(psi, a0 ^ pred['X'], b0 ^ pred['Z'])
    e = 0.75 * np.minimum(pw['X'], 0.5) + np.minimum(pw['Z'], 0.5)
    light = (W['X'].min(axis=1) <= 20) & (W['Z'].min(axis=1) <= 20)
    res['F_strict'] = F
    res['est_strict'] = np.where(light, e, np.inf)
    res['F_prod_noW'] = F
    res['est_prod_noW'] = e
    print('production: wrong %d of %d' % ((1 - F > FAIL).sum(), len(F)), flush=True)
np.savez(stem + '.npz', **res)
# verdicts against the cuts of the production chunk of this PIR
summ = json.load(open(SOFT2 + '/results.json')) if os.path.exists(SOFT2 + '/results.json') else {}
ctag = [t for t in summ if t.split('.')[1] == noise and abs(float('.'.join(t.split('.')[2:4])) - p) < 1e-12]
for name in names + (['strict', 'prod_noW'] if do_prod else []):
    F = res['F_' + name]
    est = res['est_' + name]
    bad = (1 - F > FAIL)
    line = '%-10s loose: accepted %d, wrong and accepted %d' % (name, np.isfinite(est).sum(), (bad & np.isfinite(est)).sum())
    if ctag and name in summ[ctag[0]]:
        cut = summ[ctag[0]][name]['cut']
        for t in ('1e-05', '3e-06', '1e-06'):
            c = cut.get(t)
            if c:
                acc = est <= c['cut']
                line += '; P<=%s cut %.2e: accepted %d, wrong and accepted %d' % (t, c['cut'], acc.sum(), (bad & acc).sum())
    print(line, flush=True)
