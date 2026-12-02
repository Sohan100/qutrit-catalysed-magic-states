"""Design screening (pass72b): build a knob variant into tmp/var/, check it in the engine's zero mode, run the engine
(direct, abort=1) and report the catalyst-level yield per attempt (no PS detector, tl2s rule, strict final check,
lambda = 1), its losses by reason, the catalyst life, the colz windows and the outer event load of the kept rows.
With VARDEC=1 the kept rows are also decoded with joint GARI-NMS-8 (loosest-cut failures, no forced gap).

    python varcmp.py <name> <noise> <p> <shots> <seed> '<json knob overrides>' [zero_seed]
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
zseed = int(sys.argv[7]) if len(sys.argv) > 7 else seed
od = os.path.join(mkpir.PASS72, 'tmp', 'var')
os.makedirs(od, exist_ok=True)
t_b = time.time()
path, meta = mkpir.build(noise, p, name, over, outdir=od)
t_b = time.time() - t_b
w = meta['written']
z = subprocess.run([ENGINE, path, 'zero', 'shots=200', 'seed=%d' % zseed], capture_output=True, text=True)
zz = json.loads(z.stdout.replace('\n', ''))
out = path[:-4] + '.s%d.jsonl' % seed
t0 = time.time()
r = subprocess.run([ENGINE, path, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + out],
                   capture_output=True, text=True)
agg = json.loads(r.stdout.replace('\n', ''))['agg']
eng_s = time.time() - t0
R = Rows(path)
sh = R.load(out)
ok = sh['ok']
ps = sh['ps_fired']
outer = np.array([('CAT' not in R.tags[j]) and ('PS' not in R.tags[j]) for j in range(R.ndet)])
nev = sh['D'][ok][:, outer].sum(axis=1)
dec = {}
if os.environ.get('VARDEC'):
    from dec72 import decode_rows
    import qrule72
    res, _, _ = decode_rows(path, [json.loads(l) for l in open(out)], qrule72.q0(noise, float(p)))
    Fd = res['F']
    dec = dict(dec_ok=int(len(Fd)), dec_fail=int((1 - Fd > 1e-6).sum()), dec_half=int((abs(Fd - 0.5) < 1e-6).sum()),
               P_loose=float((1 - Fd).sum() / max(1, len(Fd))))
os.remove(out)
ph = {q['name']: q for q in meta['phases']}
cat_life = ph['final_check']['t1'] - ph['catalyst_prep']['t0']
cz = meta.get('colz', [])
wins = [x['window'] for x in cz]
# catalyst Z readouts during gate 2: Z-type cycles after the first gate-2 layer's CC starts
L2 = [L for L in meta['layers'] if L['gate'] == 1]
print(json.dumps(dict(name=name, noise=noise, p=p, knobs=over, ticks=w['ntick'], ticks_orig=meta['ticks_orig'],
                      cat_life=cat_life, nloc=w['nloc'], qudit_ticks=w['qudit_ticks'],
                      peak=[w['peak_qubits'], w['peak_qutrits']], zero_viol=zz['violations'], minF=zz['min_F'],
                      shots=shots, aborted=agg['counts']['aborted'], rows=int(len(ok)),
                      ps=int(ps.sum()), tl_rej=int((~sh['tl'] & ~ps).sum()),
                      syn_rej=int((sh['tl'] & ~sh['syn0'] & ~ps).sum()),
                      lam_rej=int(((sh['lam'] != 1) & sh['catok'] & ~ps).sum()),
                      ok=int(ok.sum()), yield_cat=float(ok.sum()) / shots, mean_events=float(nev.mean()),
                      colz_rounds=sum(1 for x in cz if not x.get('skipped') and x.get('via') is None),
                      colz_windows=wins, colz_window_sum=int(sum(wins)), build_s=round(t_b, 1),
                      eng_s=round(eng_s, 1), **dec)))
