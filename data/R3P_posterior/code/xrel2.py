# XW on the laptop (agent R3P_posterior): X-sector mirrors only, recovered rows pre-extracted.
#   python3 xrel2.py extract pir chunk.jsonl.gz cand.npz rows.npz
#   python3 xrel2.py decode pir rows.npz cand.npz out_prefix start end [lam_q]
import sys, os, time, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PROTO = os.environ.get('PROTOSIM', '@QCAT_ROOT@/root/home/claude/work/protosim')
if not os.path.isdir(PROTO):
    PROTO = os.path.expanduser('~/mnt/qcat/root/home/claude/work/protosim')
sys.path.insert(0, PROTO); sys.path.insert(0, HERE)
from post.soft import pir_det_tags
mode = sys.argv[1]
t0 = time.time()
if mode == 'extract':
    from shots import load_rows
    pir, shots, candf, out = sys.argv[2:6]
    tags = pir_det_tags(pir); ndet = max(tags) + 1
    outer = json.load(open(pir[:-4] + '.outer.json'))
    c = np.load(candf)
    r = load_rows(shots, ndet, len(outer['data_ids']))
    D = r['D'][c['idx_rec']]
    np.savez_compressed(out, P=np.packbits(D, axis=1), ndet=ndet)
    print('extracted', D.shape, '%.0fs' % (time.time() - t0))
    sys.exit(0)
from post.mirror import build_mirror
from post.liftgap import LiftGap2
pir, rowsf, candf, pre = sys.argv[2:6]
start, end = int(sys.argv[6]), int(sys.argv[7])
LAMQ = float(sys.argv[8]) if len(sys.argv) > 8 else 6.5e-6
out = '%s.%06d_%06d.npz' % (pre, start, end)
if os.path.exists(out):
    print('exists', out); sys.exit(0)
tags = pir_det_tags(pir)
z = np.load(rowsf)
ndet = int(z['ndet'])
D = np.unpackbits(z['P'][start:end], axis=1)[:, :ndet]
c = np.load(candf)
res = {}
for nm, rw in (('A', 'layers'), ('B', None)):
    m = build_mirror(pir, 'X', cat_z=0.0, reject_windows=rw, lam_det=True, window=False, tref='g1', lam_soft=LAMQ,
                     rej_mode='mark')
    drop = [j for j, src in enumerate(m.det_src) if src[0] == 'pir' and 'FLAG' in tags[src[1]] and 'PS' not in tags[src[1]]]
    wit = [j for j, src in enumerate(m.det_src) if src[0] == 'pir' and ('WIT' in tags[src[1]] or 'CPF' in tags[src[1]])]
    lg = LiftGap2(m, drop_dets=drop, constraint_dets=wit)
    s = m.syndromes(D)
    s2 = s.copy()
    if drop:
        s2[:, drop] = 0
    p, g = lg.decode(s2)
    res['p' + nm] = p; res['g' + nm] = g
    if nm == 'B':
        _, res['pwB'] = lg.soft_decode(s)
pw0 = c['pwX'][start:end]
same = res['pA'] == res['pB']
pwXW = np.where(same, np.maximum(pw0, res['pwB']), np.maximum(pw0, 1 - res['pwB']))
np.savez(out + '.tmp.npz', start=start, end=end, pA=res['pA'], pB=res['pB'], gA=res['gA'], gB=res['gB'], pwB=res['pwB'], pwXW=pwXW)
os.replace(out + '.tmp.npz', out)
print('%s: %d shots in %.0fs, decisions differ %d' % (os.path.basename(out), len(D), time.time() - t0, (~same).sum()))
