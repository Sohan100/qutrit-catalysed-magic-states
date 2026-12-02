# R4V copy of R3P_posterior/code/xre2.py with a Windows protosim path; otherwise unchanged
# X sector of recovered Steane-catalyst shots decoded without the rejection windows (agent R3P_posterior, "XW").
# The production X mirror forbids X on a column qubit inside its CC/fan-out window (such shots never pass the qudit
# rule), but recovered shots are exactly the rule-rejected ones: a column X error inside a window kicks the catalyst
# (a late catalyst process) and stays on the output.  XW decodes the recovered shots with rejw=None as well and keeps
# the more pessimistic X posterior (same decision: max of the two; different decision: 1 - pw of the no-window decoder).
# xre2: the production soft posterior is read from the candidate npz (pwX) instead of being recomputed.
#   python3 xre.py pir chunk.jsonl[.gz] cand.npz out.npz [lam_q]
import sys, os, time, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PROTO = os.environ.get('PROTOSIM', '@QCAT_ROOT@/root/home/claude/work/protosim')
if not os.path.isdir(PROTO):
    PROTO = os.path.expanduser('~/mnt/qcat/root@QCAT_ROOT@/root/home/claude/work/protosim')
if not os.path.isdir(PROTO):
    PROTO = '@QCAT_ROOT@/root/home/claude/work/protosim'
sys.path.insert(0, PROTO); sys.path.insert(0, HERE)
from post.soft import SoftAnalyzer
from shots import load_rows
pir, shots, candf, out = sys.argv[1:5]
LAMQ = float(sys.argv[5]) if len(sys.argv) > 5 else 6.5e-6
t0 = time.time()
A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
B = SoftAnalyzer(pir, policy='tl2s', rejw=None, xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
print('init %.0fs' % (time.time() - t0), flush=True)
c = np.load(candf)
r = load_rows(shots, A.ndet, len(A.outer['data_ids']))
idx = c['idx_rec']
D = r['D'][idx]
del r
res = {}
for nm, An in (('A', A), ('B', B)):
    m = An.m['X']
    synd = m.syndromes(D)
    s2 = synd.copy()
    if m.flag_cols:
        s2[:, m.flag_cols] = 0
    pp, gg = m.ilp.decode(s2)
    if nm == 'B':
        _, pw = m.ilp.soft_decode(synd)
    else:
        pw = c['pwX']                      # production soft X posterior, stored by the candidate decoder
    res['p' + nm] = pp; res['g' + nm] = gg; res['pw' + nm] = pw
same = res['pA'] == res['pB']
pwXW = np.where(same, np.maximum(res['pwA'], res['pwB']), np.maximum(res['pwA'], 1 - res['pwB']))
np.savez(out, pA=res['pA'], pB=res['pB'], gA=res['gA'], gB=res['gB'], pwA=res['pwA'], pwB=res['pwB'], pwXW=pwXW)
F = c['F']; isX = np.abs(F - 0.25) < 1e-6
print('recovered %d, decisions differ %d, X failures %d (%.0fs)' % (len(idx), (~same).sum(), isX.sum(), time.time() - t0))
for nm, v in (('prod', c['pwX']), ('XW', pwXW)):
    print('%-4s ' % nm + ' | '.join('(%.0e,%.0e] %d/%.3g n%d' % (lo, hi, (isX & (0.75 * v > lo) & (0.75 * v <= hi)).sum(), 0.75 * v[(0.75 * v > lo) & (0.75 * v <= hi)].sum(), ((0.75 * v > lo) & (0.75 * v <= hi)).sum()) for lo, hi in ((0, 1e-7), (1e-7, 1e-6), (1e-6, 1e-5), (1e-5, 1e-4), (1e-4, 1e-3), (1e-3, 1.0))))
for k in np.flatnonzero(isX):
    if min(c['pwX'][k], pwXW[k]) < 1e-3:
        print('  X fail k %d pwX %.2e -> XW %.2e (pA %d pB %d pwB %.2e gA %.1f gB %.1f)' % (k, c['pwX'][k], pwXW[k], res['pA'][k], res['pB'][k], res['pwB'][k], res['gA'][k], res['gB'][k]))
