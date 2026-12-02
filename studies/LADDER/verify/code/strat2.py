"""Check 3: stratified k-fault runs over ALL noise locations (engine `strat`, abort=1, logf=1), decoded with the
production decoder (vrun.Dec = t60t.py calls, f1 from one production chunk).

    python3 strat2.py <design> <k> <shots per chunk> <seed>[,<seed>...] <tag>

One engine chunk per seed. Keeps every accepted-and-failing shot (fault list, F, gX, gZ) and score histograms, and
writes verify/runs/<tag>.json after every chunk. A_k = f_k * e_k(o) / p^k with f_k the fraction of all strat shots
(aborted included) that are accepted and fail.
"""
import glob
import json
import math
import os
import subprocess
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import vrun  # noqa: E402

design, k, nshot, seeds, tag = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), \
    [int(x) for x in sys.argv[4].split(',')], sys.argv[5]
src = vrun.pir_path(design)
fit = sorted(glob.glob('%s/studies/LADDER/out/%s_SD6_0.001/*.jsonl.gz' % (vrun.BASE, design)))[0]
D = vrun.Dec(src, vrun.QPRIOR['SD6'], fit, '%s/runs/f1_%s.json' % (vrun.VER, design))
outp = '%s/runs/%s.json' % (vrun.VER, tag)
res = json.load(open(outp)) if os.path.exists(outp) else dict(design=design, k=k, chunks=[], fails=[],
                                                               hist_fail=[0] * 21, hist_acc=[0] * 21)
done = set(c['seed'] for c in res['chunks'])
p = 1e-3
for seed in seeds:
    if seed in done:
        continue
    t0 = time.time()
    tmp = '%s/runs/%s.s%d.jsonl' % (vrun.VER, tag, seed)
    r = subprocess.run([vrun.ENGINE, src, 'strat', 'k=%d' % k, 'shots=%d' % nshot, 'seed=%d' % seed, 'abort=1',
                        'logf=1', 'out=' + tmp], stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                       universal_newlines=True)
    if r.returncode != 0:
        raise RuntimeError(r.stderr[-2000:])
    agg = json.loads(r.stdout)
    t1 = time.time()
    d = D.decode(tmp)
    fail = d['ok'] & (1 - d['F'] > 1e-6)
    hb = np.clip((d['g'] // 5).astype(int), 0, 20)
    for i in np.flatnonzero(fail):
        row = d['rows'][i]
        res['fails'].append(dict(seed=seed, s=int(row['s']), fl=row.get('fl'), F=float(d['F'][i]),
                                 gX=float(d['gX'][i]), gZ=float(d['gZ'][i]), g=float(d['g'][i]),
                                 det=row.get('det')))
        res['hist_fail'][hb[i]] += 1
    for i in np.flatnonzero(d['ok']):
        res['hist_acc'][hb[i]] += 1
    nloc = agg['nloc_main']
    res['nloc'] = nloc
    res['chunks'].append(dict(seed=seed, shots=agg['agg']['shots'], counts=agg['agg']['counts'],
                              accepted_tl2s=int(d['ok'].sum()), fails=int(fail.sum()),
                              t_engine=t1 - t0, t_decode=time.time() - t1))
    os.remove(tmp)
    N = sum(c['shots'] for c in res['chunks'])
    nf = len(res['fails'])
    o = p / (1 - p)
    ek = math.comb(nloc, k) * o ** k / p ** k
    res['N'] = N
    res['e_k_over_pk'] = ek
    res['A_k'] = nf / N * ek
    for G in (0, 15, 30, 45, 60, 85):
        m = sum(1 for f in res['fails'] if f['g'] >= G)
        res['A_k_ge%d' % G] = m / N * ek
        res['A_k_ge%d_95up' % G] = (m if m else 0) / N * ek if m else 3.0 / N * ek
    json.dump(res, open(outp, 'w'), indent=1)
    print('seed %d shots %d acc %d fails %d (%.0fs engine, %.0fs decode) | N %d A_k %.1f, >=45 dB: %d, >=85 dB: %d'
          % (seed, agg['agg']['shots'], int(d['ok'].sum()), int(fail.sum()), t1 - t0, time.time() - t1, N,
             res['A_k'], sum(1 for f in res['fails'] if f['g'] >= 45), sum(1 for f in res['fails'] if f['g'] >= 85)),
          flush=True)
