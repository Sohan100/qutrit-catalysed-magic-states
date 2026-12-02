"""LADDER exact: fault lists of the production failures.

Reruns production chunks with the production engine and the same seed (direct, abort=1, so the shots are identical)
and logf=1, decodes them exactly as t60t does (f1 fitted on the chunk itself), and keeps every tl2s-accepted shot
with 1 - F > 1e-6 together with its sampled fault list.

    python3 mine.py <pir> <q> <out json> <seed> [<seed> ...]
"""
import json, os, subprocess, sys, time
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dec import Dec  # noqa: E402

B = '@QCAT_ROOT@'
ENG = B + '/studies/R12R_rtcorr/engine/protosim_r12'
pir, q, outp = sys.argv[1], float(sys.argv[2]), sys.argv[3]
seeds = [int(s) for s in sys.argv[4:]]
tmp = outp + '.tmp.jsonl'
D = Dec(pir, q)
res = []
for sd in seeds:
    t0 = time.time()
    subprocess.check_call([ENG, pir, 'direct', 'shots=100000', 'seed=%d' % sd, 'abort=1', 'out=' + tmp, 'logf=1'],
                          stdout=subprocess.DEVNULL)
    rows = [json.loads(l) for l in open(tmp)]
    keep, D0, fx, fz, psi, ok = D.load_rows(rows)
    D.TE.fit(D0[ok])
    keep, r = D.run(rows)
    bad = np.flatnonzero(1 - r['F'] > 1e-6)
    for i in bad:
        d = keep[r['sel'][i]]
        res.append(dict(seed=sd, s=d['s'], F=float(r['F'][i]), gX=float(r['gX'][i]), gZ=float(r['gZ'][i]),
                        g=float(r['g'][i]), fl=d['fl'], det=d['det'], nf=d['nf']))
    print('seed', sd, 'rows', len(rows), 'accepted', int(r['ok'].sum()), 'fails', len(bad), '%.0fs' % (time.time() - t0),
          flush=True)
    os.remove(tmp)
json.dump(res, open(outp, 'w'))
print('total fails', len(res))
