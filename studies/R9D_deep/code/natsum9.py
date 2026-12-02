# Natural-chunk summary for the 2D cut (agent R9D_deep): for every (pass est cut e, growth key cut c) of the grid the
# number of accepted rows, the sum of the decoder's own estimate (rest) and the direct failures (1 - F > 1e-6, grow:ZM),
# plus attempts and CPREP aborts (restart bookkeeping).  A few kB per chunk, so pools move between the laptop and the
# cloud as json.   python3 natsum9.py <out.json> <prefix> [<prefix> ...]   (prefix = <dir>/<design>.<noise>.<p>.s<seed>)
import sys, json, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from e2e_lowp import zm
ECUTS = (1.0, 1e-5, 1e-6, 3e-7, 1e-7, 3e-8, 1e-8, 3e-9, 1e-9)
KCUTS = tuple(range(0, 116, 5))
D = int(os.environ.get('NAT_D', '11'))
out = []
for pre in sys.argv[2:]:
    if not os.path.exists('%s.g%d.npz' % (pre, D)):
        continue
    eng = json.load(open(pre + '.engine.json'))['agg']
    gen = json.load(open(pre + '.gen.json'))
    pir = os.environ.get('NAT_PIR') or gen['pir']
    for cand in (pir, pir.replace('@QCAT_ROOT@', os.path.expanduser('~/mnt/qcat')), pir.replace('@QCAT_ROOT@/studies', '@QCAT_ROOT@/studies')):
        if os.path.exists(cand[:-4] + '.meta.json'):
            pir = cand; break
    meta = json.load(open(pir[:-4] + '.meta.json'))
    cpt = set(t for t, g in zip(meta['det_tick'], meta['det_tags']) if 'PS' in g and 'CPREP' in g)
    ncp = sum(c for t, c in eng['abort_hist'].items() if int(t) in cpt)
    # pass volume in qudit-rounds (E's vol.py rule with one simplification: completed attempts are charged to the end,
    # an upper bound, since TL2-rejected attempts really stop at the rejection tick) and the qubit part of CPREP aborts
    TPR = {'SI1000': 11.0, 'SD6': 6.0}[meta['noise']['name']]
    lc = np.array(meta['live_counts']); cum = np.concatenate([[0], np.cumsum(lc.sum(axis=1))])
    cumq = np.concatenate([[0], np.cumsum(lc[:, 0])])
    ideal = [ph for ph in meta['meta']['protocol'].get('phases', []) if ph['name'] == 'ideal_final_round']
    c_end = int(np.searchsorted(np.array(meta['tick_orig']), ideal[0]['t0']))
    nab = sum(eng['abort_hist'].values())
    V = sum(c * cum[min(int(t) + 1, c_end)] for t, c in eng['abort_hist'].items()) + (int(eng['shots']) - nab) * cum[c_end]
    Vcpq = sum(c * cumq[min(int(t) + 1, c_end)] for t, c in eng['abort_hist'].items() if int(t) in cpt)
    nq = int(meta['nqubits'])
    z = np.load('%s.g%d.npz' % (pre, D)); w = np.load(pre + '.w.npz')
    assert np.array_equal(z['s'], w['s'])
    gZm, FZm = zm(z)
    cal = lambda x: 1.0 / (1.0 + 10.0 ** (np.asarray(x, float) / 10.0))
    K = np.minimum(z['gX'], gZm); E = w['est']; R = 0.75 * cal(z['gX']) + cal(gZm); BAD = 1 - FZm
    grid = []
    for e in ECUTS:
        for c in KCUTS:
            m = (K >= c) & (E <= e)
            grid.append([e, c, int(m.sum()), float(R[m].sum()), int((m & (BAD > 1e-6)).sum()), float(BAD[m & (BAD > 1e-6)].sum())])
    fails = [[float(K[j]), float(E[j]), float(BAD[j])] for j in np.flatnonzero(BAD > 1e-6)]
    out.append(dict(chunk=os.path.basename(pre), N=int(eng['shots']), ncp=int(ncp), acc=int(len(K)), grid=grid, fails=fails,
                    V=float(V / TPR), Vcpq=float(Vcpq / TPR), nq=nq, tpr=TPR))
if os.environ.get('NAT_POOL') and out:            # one pooled entry (grids summed), small enough to move as text
    G = {}
    for o in out:
        for e, c, n, rs, kd, od in o['grid']:
            g = G.setdefault((e, c), [0, 0.0, 0, 0.0]); g[0] += n; g[1] += rs; g[2] += kd; g[3] += od
    out = [dict(chunk=','.join(o['chunk'] for o in out), N=sum(o['N'] for o in out), ncp=sum(o['ncp'] for o in out),
                V=sum(o['V'] for o in out), Vcpq=sum(o['Vcpq'] for o in out), nq=out[0]['nq'], tpr=out[0]['tpr'],
                acc=sum(o['acc'] for o in out), grid=[[e, c, v[0], float('%.4g' % v[1]), v[2], float('%.4g' % v[3])]
                                                       for (e, c), v in sorted(G.items())],
                fails=[f for o in out for f in o['fails']])]
json.dump(out, open(sys.argv[1], 'w'))
print('%d chunks, %d attempts, %d accepted rows' % (len(out), sum(o['N'] for o in out), sum(o['acc'] for o in out)))
