"""Run plug-in decoders on the OK rows of a regenerated chunk (same rows and order as post/bbpass.py).
    python run_dec.py <noise> <p> <seed> <dec1,dec2,...> [limit] [stride]
Writes out/<tag>.base.npz once (idx, a0, b0, psi, syndromes of both sectors) and out/<tag>.dec_<name>.npz per
decoder with predX, predZ, gX, gZ, plainX, plainZ, wX, wZ, F (forced-argmin prediction), Fplain, time per unique
syndrome tX, tZ, and the shot subset `sub` (positions into idx) when limit/stride select a subset.
"""
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *  # noqa
import decoders as DEC  # noqa

noise, p, seed = sys.argv[1], float(sys.argv[2]), int(sys.argv[3])
names = sys.argv[4].split(',')
limit = int(sys.argv[5]) if len(sys.argv) > 5 else 0
stride = int(sys.argv[6]) if len(sys.argv) > 6 else 1
tag = chunk_tag('s2k', noise, p, seed)
P = Pass(pir_path('s2k', noise, p), q_for(p))
basef = '%s/%s.base.npz' % (OUT, tag)
if not os.path.exists(basef):
    sh = P.load('%s/%s.jsonl' % (OUT, tag))
    idx = np.flatnonzero(sh['ok'])
    a0, b0 = P.obs_frame(sh, idx)
    sX = P.syndromes('X', sh['D'][idx])
    sZ = P.syndromes('Z', sh['D'][idx])
    np.savez(basef, idx=idx, a0=a0, b0=b0, psi=sh['psi'][idx], sX=sX, sZ=sZ, n_total=n_total(tag),
             n_rows=sh['D'].shape[0], ps_fired=sh['ps_fired'].sum(), lam_bad=(sh['lam'] != 1).sum(),
             syn0_bad=(~sh['syn0']).sum(), tl2_bad=(~sh['tl2']).sum())
z = np.load(basef)
S = len(z['idx'])
sub = np.arange(S)[::stride]
if limit:
    sub = sub[:limit]
sfx = '' if (limit == 0 and stride == 1) else '.sub%d_%d' % (limit, stride)
for name in names:
    outf = '%s/%s.dec_%s%s.npz' % (OUT, tag, name, sfx)
    if os.path.exists(outf):
        continue
    res = {}
    for s in 'XZ':
        dec = DEC.get(name)
        dm = P.dem_matrix(s)
        pri = P.prob[s]['p']
        syn = z['s' + s][sub]
        t0 = time.process_time()
        pred, gap = dec(dm, pri, syn)
        res['pred' + s] = pred
        res['g' + s] = gap
        res['plain' + s] = dec.last_plain
        res['w' + s] = dec.last_w
        res['t' + s] = dec.last_time
        res['u' + s] = dec.last_unique
        res['T' + s] = time.process_time() - t0
        if hasattr(dec, 'last_aux'):
            res['aux' + s] = dec.last_aux
    a = z['a0'][sub] ^ res['predX']
    b = z['b0'][sub] ^ res['predZ']
    F = fidelity(z['psi'][sub], a, b)
    Fp = fidelity(z['psi'][sub], z['a0'][sub] ^ res['plainX'], z['b0'][sub] ^ res['plainZ'])
    np.savez(outf, sub=sub, F=F, Fplain=Fp, **res)
    print('%s %s: %d shots, unique X %d Z %d, %.2f / %.2f ms per unique syndrome, total %.0fs; fail (1-F>1e-6) '
          'forced %d plain %d' % (tag, name, len(sub), res['uX'], res['uZ'], 1e3 * res['tX'], 1e3 * res['tZ'],
                                  res['TX'] + res['TZ'], (1 - F > 1e-6).sum(), (1 - Fp > 1e-6).sum()), flush=True)
