# Replay campaign chunks with fault logging and classify their strict-cut production failures by core family
# (agent R7F_lowP). The engine is deterministic: same PIR and seed give the campaign's shots.
#   python3 valcamp.py <list.json> <out.json>
import sys, json, os, subprocess
import numpy as np
sys.path.insert(0, '/tmp/claude-0/decstudy/R7F_lowP/code'); sys.path.insert(0, '/home/claude/work/protosim')
from fam import Families, locmap
from post.soft import SoftAnalyzer
R = '/tmp/claude-0/decstudy/R7F_lowP'
E = '/home/claude/work/protosim/engine/protosim_v9'
PIR = {'dev18j_SI1000_0.001': '/tmp/claude-0/decstudy/R2M_deep/pir/dev18jrx_SI1000_0.001.pir',
       'dev22j_SD6_0.001': '/tmp/claude-0/decstudy/R2M_deep/pir/dev22jrx_SD6_0.001.pir',
       'dev17l_SI1000_0.001': '/tmp/claude-0/decstudy/R2I_compact/pir/dev17lrx_SI1000_0.001.pir',
       'dev22q_SD6_0.001': '/tmp/claude-0/decstudy/R2I_compact/pir/dev22qrx_SD6_0.001.pir'}
for d, b in (('dev18j_SI1000', 'dev18jrx_SI1000'), ('dev22j_SD6', 'dev22jrx_SD6'), ('dev17l_SI1000', 'dev17lrx_SI1000'), ('dev22q_SD6', 'dev22qrx_SD6')):
    PIR[d + '_0.0005'] = R + '/pir5/%s_0.0005.pir' % b
lst = json.load(open(sys.argv[1])); outp = sys.argv[2]
res = json.load(open(outp)) if os.path.exists(outp) else {}
bychunk = {}
for st, n, i, e, b, nok in lst:
    bychunk.setdefault((st, n, nok), []).append((i, e, b))
for (st, n, nok), fl in bychunk.items():
    key = st
    if key in res:
        continue
    d = st.split('/')[0]; seed = int(st.split('.s')[-1])
    pir = PIR[d]
    famf = R + '/fam/%s.fam.json' % os.path.basename(pir)[:-4]
    tmp = R + '/val/replay.jsonl'
    subprocess.run(['nice', '-n', '10', E, pir, 'direct', 'shots=%d' % n, 'seed=%d' % seed, 'abort=1', 'logf=1', 'out=' + tmp],
                   check=True, stdout=subprocess.DEVNULL)
    A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=1e-5, rej_mode='mark')
    ok = A.load(tmp)['ok']
    rows = []
    for l in open(tmp):
        dd = json.loads(l)
        if dd.get('st') in ('accepted', 'completed') and 'fin' in dd:
            rows.append(dd)
    idx = np.flatnonzero(ok)
    Fm = Families(famf, pir)
    lm = Fm.lm
    out = []
    for i, e, b in fl:
        r = rows[idx[i]]
        c = Fm.counts(r['fl'])
        cat = [[x[0], lm[x[0]][0], lm[x[0]][1], list(lm[x[0]][2]), x[1:]] for x in r['fl'] if not lm[x[0]][1].startswith('Q')]
        out.append(dict(i=i, est=e, bad=b, nf=r['nf'], counts=c, cat_faults=cat,
                        nq=sum(1 for x in r['fl'] if lm[x[0]][1].startswith('Q'))))
    res[key] = dict(ok_match=bool(len(idx) == nok), n_ok=int(len(idx)), n_ok_campaign=nok, fails=out)
    json.dump(res, open(outp, 'w'), indent=1)
    os.remove(tmp)
    print(key, 'ok rows', len(idx), 'campaign', nok, [(o['est'], o['counts']) for o in out], flush=True)
