# XW for a slice of the recovered shots (laptop-friendly version of xre.py, agent R3P_posterior).
# Decodes the X sector of recovered Steane-catalyst shots with the production mirror (rejection windows marked, decision
# pA) and without rejection windows (decision pB, soft pwB).  pwXW = max(pwX_prod, pwB) if pA == pB else
# max(pwX_prod, 1 - pwB).
#   python3 xrel.py pir chunk.jsonl[.gz] cand.npz out_prefix start end [lam_q]
import sys, os, time, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PROTO = os.environ.get('PROTOSIM', '@QCAT_ROOT@/root/home/claude/work/protosim')
if not os.path.isdir(PROTO):
    PROTO = os.path.expanduser('~/mnt/qcat/root/home/claude/work/protosim')
sys.path.insert(0, PROTO); sys.path.insert(0, HERE)
from post.soft import SoftAnalyzer
from shots import load_rows
pir, shots, candf, pre = sys.argv[1:5]
start, end = int(sys.argv[5]), int(sys.argv[6])
LAMQ = float(sys.argv[7]) if len(sys.argv) > 7 else 6.5e-6
out = '%s.%06d_%06d.npz' % (pre, start, end)
if os.path.exists(out):
    print('exists', out); sys.exit(0)
t0 = time.time()
c = np.load(candf)
idx = c['idx_rec'][start:end]
A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
B = SoftAnalyzer(pir, policy='tl2s', rejw=None, xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
t1 = time.time()
r = load_rows(shots, A.ndet, len(A.outer['data_ids']))
D = r['D'][idx]
del r
t2 = time.time()
mA, mB = A.m['X'], B.m['X']
sA = mA.syndromes(D)
if mA.flag_cols:
    sA[:, mA.flag_cols] = 0
pA, gA = mA.ilp.decode(sA)
sB = mB.syndromes(D)
sB2 = sB.copy()
if mB.flag_cols:
    sB2[:, mB.flag_cols] = 0
pB, gB = mB.ilp.decode(sB2)
_, pwB = mB.ilp.soft_decode(sB)
pw0 = c['pwX'][start:end]
same = pA == pB
pwXW = np.where(same, np.maximum(pw0, pwB), np.maximum(pw0, 1 - pwB))
np.savez(out + '.tmp.npz', start=start, end=end, pA=pA, pB=pB, gA=gA, gB=gB, pwB=pwB, pwXW=pwXW)
os.replace(out + '.tmp.npz', out)
print('%s: %d shots, init %.0fs load %.0fs decode %.0fs, differ %d' % (os.path.basename(out), len(idx), t1 - t0, t2 - t1, time.time() - t2, (~same).sum()))
