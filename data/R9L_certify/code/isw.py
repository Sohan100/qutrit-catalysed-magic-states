# Exact importance weights of forced-core shots (fam.py) and per-shot outcome arrays. Agent R7F_lowP.
#   python isw.py <fam.json> <pir> <gen.json | natural> <shots.jsonl> <dec.npz | acc> <out.npz>
# gen.json: the mixture used by isgen.py (beta, R). natural: plain direct shots (w = 1), only the core counts are kept.
# dec.npz from dec_is.py (ok, est, F per kept row); 'acc' computes the tl2s acceptance only (no outer decode).
import sys, json, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fam_r7h import Families
famf, pir, genf, shots, decf, outp = sys.argv[1:7]
Fm = Families(famf, pir)
rows = []; raw = []
with open(shots) as fh:
    for l in fh:
        d = json.loads(l)
        if d.get('st') in ('accepted', 'completed') and 'fin' in d:
            rows.append((d['s'], d.get('fl', []))); raw.append(l)
if decf == 'acc':
    PROTOSIM = os.environ.get('PROTOSIM_ROOT', '@QCAT_ROOT@/root/home/claude/work/protosim')
    for cand in (PROTOSIM, '@QCAT_ROOT@/root/home/claude/work/protosim'):
        if os.path.isdir(cand):
            sys.path.insert(0, cand); break
    from post.soft import SoftAnalyzer
    A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=1e-5, rej_mode='mark')
    ok = A.load(shots)['ok']
    est = np.full(ok.sum(), np.nan); F = np.full(ok.sum(), np.nan)
else:
    z = np.load(decf)
    ok = z['ok']; est = z['est']; F = z['F']
    assert np.array_equal(z['s'], np.array([r[0] for r in rows]))
assert len(ok) == len(rows)
idx = np.flatnonzero(ok)
if genf == 'natural':
    beta = None
else:
    g = json.load(open(genf)); beta = g['beta']
cnt = {m: np.zeros(len(idx), dtype=np.int64) for m in ('X', 'T', 'H', 'H2', 'HX', 'XA', 'P', 'S', 'Q4', 'Q5')}
w = np.ones(len(idx))
for j, i in enumerate(idx):
    c = Fm.counts(rows[i][1])
    for m in cnt:
        cnt[m][j] = c[m]
    if beta is not None:
        w[j] = Fm.weight(c, beta)
if decf != 'acc':
    with open(outp[:-4] + '.fails.jsonl', 'w') as fo:
        for j, i in enumerate(idx):
            if 1 - F[j] > 1e-6:
                d = json.loads(raw[i]); d['est'] = float(est[j]); d['Fdec'] = float(F[j]); d['w'] = float(w[j])
                d['NX'] = int(cnt['X'][j]); d['NT'] = int(cnt['T'][j]); d['NH'] = int(cnt['H'][j]); d['NH2'] = int(cnt['H2'][j]); d['NHX'] = int(cnt['HX'][j]); d['NXA'] = int(cnt['XA'][j]); d['NP'] = int(cnt['P'][j]); d['NS'] = int(cnt['S'][j]); d['NQ4'] = int(cnt['Q4'][j]); d['NQ5'] = int(cnt['Q5'][j])
                fo.write(json.dumps(d) + '\n')
np.savez(outp, s=np.array([rows[i][0] for i in idx], dtype=np.int64), est=est, F=F, w=w,
         NX=cnt['X'], NT=cnt['T'], NH=cnt['H'], NH2=cnt['H2'], NHX=cnt['HX'], NXA=cnt['XA'], NP=cnt['P'], NS=cnt['S'], NQ4=cnt['Q4'], NQ5=cnt['Q5'], n_kept=len(rows))
print('kept %d ok %d | cores among ok: X %d T %d H %d | zero-weight ok rows %d' % (
    len(rows), len(idx), (cnt['X'] > 0).sum(), (cnt['T'] > 0).sum(), (cnt['H'] > 0).sum(),
    int((w == 0).sum()) if beta is not None else 0))
