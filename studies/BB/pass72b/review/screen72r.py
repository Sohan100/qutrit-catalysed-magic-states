"""Reviewer: screen a knob variant of the pass72b PIR against production, with the production decoder and score.

Builds mkpir.py's knobs plus the overrides into review/tmp/var, checks the engine's zero mode, runs the engine
(direct, abort=1), applies tl2s and lambda, decodes with joint GARI-NMS-8 (dec72.py), then, as follows:
  1. the unforced Tesseract class (stage1b.py's settings) of every GARI failure and of a random sample of accepted
     shots, to estimate Tesseract's failure rate;
  2. the forced gap (gap72.py's TessGap, beam 8, two orders, three classes) of every GARI failure.
Prints one JSON line and writes review/out/screen_<name>_<noise>_<p>.json.

    python screen72r.py <name> <noise> <p> <shots> <seed> '<json overrides>' [tess sample]
"""
import json
import os
import subprocess
import sys
import time

import numpy as np

P72 = '@QCAT_ROOT@/studies/BB/pass72b'
REV = P72 + '/review'
sys.path.insert(0, P72 + '/code')
import patch72  # noqa: E402,F401  (zevery rounds wait for colz ancillas)
import mkpir  # noqa: E402
import qrule72  # noqa: E402
from dec72 import decode_rows  # noqa: E402
from tess72 import TessGap, forced_gap, DB  # noqa: E402
from tesseract_decoder import tesseract, utils  # noqa: E402
from post.decoders import fidelity  # noqa: E402

ENGINE = '@QCAT_ROOT@/studies/R12R_rtcorr/engine/protosim_r12'
name, noise, p, shots, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
over = json.loads(sys.argv[6]) if len(sys.argv) > 6 else {}
nts = int(sys.argv[7]) if len(sys.argv) > 7 else 3000
od = os.path.join(REV, 'tmp', 'var')
os.makedirs(od, exist_ok=True)
t0 = time.time()
path, meta = mkpir.build(noise, p, name, over, outdir=od)
w = meta['written']
z = subprocess.run([ENGINE, path, 'zero', 'shots=200', 'seed=%d' % seed], capture_output=True, text=True)
zz = json.loads(z.stdout.replace('\n', ''))
out = path[:-4] + '.s%d.jsonl' % seed
r = subprocess.run([ENGINE, path, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + out],
                   capture_output=True, text=True, check=True)
rows = [json.loads(l) for l in open(out)]
os.remove(out)
q = qrule72.q0(noise, float(p))
res, M, G = decode_rows(path, rows, q)
F = res['F']
S = len(F)
Fs = np.stack([fidelity(res['psi'], res['a0'] ^ (c & 1), res['b0'] ^ (c >> 1)) for c in range(4)], axis=1)
ct = Fs.argmax(axis=1)
chat = res['pred'][:, 0].astype(int) + 2 * res['pred'][:, 1].astype(int)
bad = chat != ct
ecls = np.bincount((chat ^ ct)[bad], minlength=4)[1:].tolist()
syn = np.unpackbits(res['syn'], axis=1)[:, :M.nd]
# unforced Tesseract on failures and on a random sample
cfg = tesseract.TesseractConfig(dem=M.dem(), det_beam=8, beam_climbing=True, no_revisit_dets=True, merge_errors=True,
                                pqlimit=50000, num_det_orders=2, det_order_method=utils.DetOrder.DetIndex, seed=2384753)
dec = cfg.compile_decoder()
rng = np.random.default_rng(seed)
samp = np.sort(rng.choice(S, min(nts, S), replace=False))


def tcls(i):
    e = list(dec.decode_to_errors(syn[i].astype(bool)))
    o = np.asarray(dec.get_observables_from_errors(e), dtype=int)
    return int(o[0] + 2 * o[1])


ts = np.array([tcls(i) for i in samp])
tfail_samp = int((ts != ct[samp]).sum())
tf_on_fail = np.array([tcls(i) for i in np.flatnonzero(bad)])
T = TessGap(M.dem())
gaps = []
for i in np.flatnonzero(bad):
    W, low, cpu = T.class_weights(syn[i], chat=int(chat[i]), full=False)
    gaps.append(float(forced_gap(W[None, :], np.array([chat[i]]), np.array([np.inf]))[0] * DB))
gaps = np.array(gaps)
ph = {x['name']: x for x in meta['phases']}
o = dict(name=name, noise=noise, p=p, knobs=over, ticks=w['ntick'], nloc=w['nloc'], qudit_ticks=w['qudit_ticks'],
         cat_life=ph['final_check']['t1'] - ph['catalyst_prep']['t0'], zero_viol=zz['violations'],
         attempts=shots, accepted=S, yield_=S / shots, gari_fail=int(bad.sum()), gari_rate=float(bad.mean()),
         gari_err_class=ecls, P_loose=float((1 - F).mean()), mean_events=float(res['nev'].mean()),
         tess_sample=len(samp), tess_fail_sample=tfail_samp, tess_rate_est=tfail_samp / max(1, len(samp)),
         tess_also_fails_on_gari_fail=int((tf_on_fail != ct[bad]).sum()) if bad.any() else 0,
         fail_gap_ge20=int((gaps >= 20).sum()), fail_gap_ge30=int((gaps >= 30).sum()),
         fail_gaps_top=sorted(np.round(gaps, 1).tolist())[-12:], seconds=round(time.time() - t0))
json.dump(o, open(os.path.join(REV, 'out', 'screen_%s_%s_%s.json' % (name, noise, p)), 'w'), indent=1)
np.savez_compressed(os.path.join(od, '%s_%s_%s.s%d.dec.npz' % (name, noise, p, seed)),
                    F=F, chat=chat, ct=ct, syn=res['syn'], nev=res['nev'], nd=M.nd, fail_gaps=gaps)
print(json.dumps(o), flush=True)
