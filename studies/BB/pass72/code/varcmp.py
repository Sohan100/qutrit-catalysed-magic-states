"""Design screening: build a knob variant of the pass into tmp/var/, run the engine (direct, abort=1) and report the
catalyst acceptance, its losses and the outer detection-event load of the accepted rows.
    python varcmp.py <name> <noise> <p> <shots> <seed> '<json knob overrides>'
"""
import json
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import mkpir  # noqa: E402
from accept72 import Rows  # noqa: E402

ENGINE = '@QCAT_ROOT@/studies/R12R_rtcorr/engine/protosim_r12'

name, noise, p, shots, seed = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
over = json.loads(sys.argv[6]) if len(sys.argv) > 6 else {}
od = os.path.join(mkpir.PASS72, 'tmp', 'var')
os.makedirs(od, exist_ok=True)
path, meta = mkpir.build(noise, p, name, over, outdir=od)
w = meta['written']
z = subprocess.run([ENGINE, path, 'zero', 'shots=200', 'seed=3'], capture_output=True, text=True)
zz = json.loads(z.stdout.replace('\n', ''))
out = path[:-4] + '.s%d.jsonl' % seed
t0 = time.time()
r = subprocess.run([ENGINE, path, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + out],
                   capture_output=True, text=True)
agg = json.loads(r.stdout.replace('\n', ''))['agg']
R = Rows(path)
sh = R.load(out)
ok = sh['ok']
outer = np.array([('CAT' not in R.tags[j]) and ('PS' not in R.tags[j]) for j in range(R.ndet)])
nev = sh['D'][ok][:, outer].sum(axis=1)
dec = {}
if os.environ.get('VARDEC'):
    from dec72 import decode_rows
    sys.path.insert(0, HERE)
    import qrule72
    res, _, _ = decode_rows(path, [json.loads(l) for l in open(out)], qrule72.q0(noise, float(p)))
    Fd = res['F']
    dec = dict(dec_ok=int(len(Fd)), dec_fail=int((1 - Fd > 1e-6).sum()), dec_half=int((abs(Fd - 0.5) < 1e-6).sum()),
               P_loose=float((1 - Fd).sum() / max(1, len(Fd))))
print(json.dumps(dict(name=name, noise=noise, p=p, ticks=w['ntick'], nloc=w['nloc'], qudit_ticks=w['qudit_ticks'],
                      peak=[w['peak_qubits'], w['peak_qutrits']], zero_viol=zz['violations'], minF=zz['min_F'],
                      shots=shots, aborted=agg['counts']['aborted'], abort_hist=agg['abort_hist'],
                      rows=int(len(ok)), catrule_rej=int((~sh['catok'] & ~sh['ps_fired']).sum()),
                      lam_rej=int(((sh['lam'] != 1) & sh['catok'] & ~sh['ps_fired']).sum()),
                      ok=int(ok.sum()), yield_cat=float(ok.sum()) / shots, mean_events=float(nev.mean()),
                      eng_s=round(time.time() - t0, 1), **dec)))
