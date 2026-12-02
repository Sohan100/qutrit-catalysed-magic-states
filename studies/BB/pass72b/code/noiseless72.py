"""Noiseless check of a pass PIR: the engine's `zero` mode (every random ideal outcome drawn, every detector must be
0, lambda = 1, strict F = 1), then the same rows through the catalyst rule, the joint mirror, GARI-NMS-8 and the
Tesseract forced gap: every row must pass the catalyst rule, have an all-zero mirror syndrome, get no correction from
GARI and F = 1 after the (absent) correction.

    python noiseless72.py <pir> <q> [shots] [seed]

(pass72b copy: tl2s acceptance through accept72, seed argument, the catalyst checks of the tl2s rule reported apart.)
"""
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from accept72 import Rows  # noqa: E402
from mirror72 import JointMirror  # noqa: E402
from gari72 import GariJoint  # noqa: E402
from tess72 import TessGap, forced_gap, DB  # noqa: E402
from post.decoders import fidelity  # noqa: E402

ENGINE = '@QCAT_ROOT@/studies/R12R_rtcorr/engine/protosim_r12'

pir, q = sys.argv[1], float(sys.argv[2])
shots = int(sys.argv[3]) if len(sys.argv) > 3 else 2000
seed = int(sys.argv[4]) if len(sys.argv) > 4 else 11
out = os.path.join(HERE, '..', 'tmp', os.path.basename(pir)[:-4] + '.zero.jsonl')
r = subprocess.run([ENGINE, pir, 'zero', 'shots=%d' % shots, 'seed=%d' % seed, 'out=' + out], capture_output=True, text=True)
eng = json.loads(r.stdout.replace('\n', ''))
R = Rows(pir)
sh = R.load(out)
M = JointMirror(pir, q)
syn = M.syndromes(sh['D'])
a0, b0 = M.frame_obs(sh['fx'], sh['fz'])
G = GariJoint(M.dem(), M.typ)
g = G.decode(syn)
F = fidelity(sh['psi'], a0 ^ g['pred'][:, 0], b0 ^ g['pred'][:, 1])
T = TessGap(M.dem())
W, low, cpu = T.class_weights(syn[0], chat=0, full=True)
res = dict(pir=os.path.basename(pir), engine_violations=eng['violations'], engine_min_F=eng['min_F'],
           engine_counts=eng['agg']['counts'], rows=int(len(F)), catalyst_rule_ok=int(sh['ok'].sum()), tl2s_ok=int(sh['tl'].sum()),
           final_syndrome_zero=int(sh['syn0'].sum()), ps_fired=int(sh['ps_fired'].sum()), seed=seed,
           lam_ne_1=int((sh['lam'] != 1).sum()), mirror_syndrome_nonzero=int(syn.any(axis=1).sum()),
           frame_a0_nonzero=int(a0.sum()), frame_b0_nonzero=int(b0.sum()),
           gari_correction_nonzero=int(g['pred'].any(axis=1).sum()), min_F_decoded=float(F.min()),
           tesseract_class_weights_zero_syndrome=[round(float(x), 2) for x in W],
           tesseract_gap_zero_syndrome_dB=round(float(forced_gap(W[None], np.array([0]), np.array([np.inf]))[0] * DB), 1))
os.remove(out)
print(json.dumps(res))
