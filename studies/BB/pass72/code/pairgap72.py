"""Tesseract forced gap (gap72 settings) of the shots of the failing pairs of pairs72.py: are they removed by the
operating cut?   python pairgap72.py <pir> <q> <pairs.json>"""
import sys, json, numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/BB/pass72/code')
from force72 import Forcer
from tess72 import TessGap, forced_gap, DB
from post.decoders import fidelity
import subprocess, os
pir, q, pj = sys.argv[1], float(sys.argv[2]), sys.argv[3]
r = json.load(open(pj))
Fo = Forcer(pir, q, workdir=os.path.join(os.path.dirname(pj), 'pairs_tmp'))
T = TessGap(Fo.M.dem())
seen = set()
out = []
for b in r['random']['bad'] + r['window']['bad']:
    key = json.dumps(b['faults'])
    if key in seen:
        continue
    seen.add(key)
    ff = os.path.join(Fo.wd, 'pg.faults')
    open(ff, 'w').write('\n'.join('@%d %s' % (loc, ' '.join(map(str, pa))) for loc, pa in b['faults']) + '\n')
    o = os.path.join(Fo.wd, 'pg.jsonl')
    subprocess.run([Fo.__class__.__module__ and '@QCAT_ROOT@/studies/R12R_rtcorr/engine/protosim_r12', Fo.zpir, 'direct', 'shots=4', 'seed=9', 'abort=1', 'force=' + ff, 'out=' + o], check=True, capture_output=True)
    sh = Fo.R.load([json.loads(l) for l in open(o)])
    idx = np.flatnonzero(sh['ok'])
    syn = Fo.M.syndromes(sh['D'][idx])
    a0, b0 = Fo.M.frame_obs(sh['fx'][idx], sh['fz'][idx])
    g = Fo.G.decode(syn)
    F = fidelity(sh['psi'][idx], a0 ^ g['pred'][:, 0], b0 ^ g['pred'][:, 1])
    gaps = []
    for i in range(len(idx)):
        ch = int(g['pred'][i, 0]) + 2 * int(g['pred'][i, 1])
        W, low, cpu = T.class_weights(syn[i], chat=ch, full=False)
        gaps.append(float(forced_gap(W[None], np.array([ch]), np.array([np.inf]))[0] * DB))
    rec = dict(faults=b['faults'], accepted=int(len(idx)), F=[round(float(x), 3) for x in F], gap_dB=[round(x, 1) for x in gaps])
    out.append(rec)
    print(json.dumps(rec), flush=True)
json.dump(out, open(pj[:-5] + '.failgaps.json', 'w'), indent=1)
