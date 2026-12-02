# Agent R7H: dec_is.py of R7F with the extended transient table (liftgap_h.TransientExtrasH; R7H_PURE=0 drops the
# outcomes with no outer signature).  Production pass decoder of set 3b (t60t.py: tl2s policy, X LiftGap2, Z LiftGap2 with catalyst transients) with the
# transient table frozen from a natural production chunk, so that every forced chunk is decoded by the same function
# of its detectors (t60t fits the single-deviation frequencies on the chunk it decodes). Agent R7F_lowP.
#   python dec_h.py <pir> <shots.jsonl> <q> <f1.json | fit:out.json> <out.npz> [rep=<factor>]
# With fit:<path> the table is fitted on this chunk (natural chunk) and saved, as t60t does.
# Output arrays over the shots kept by SoftAnalyzer.load (st accepted/completed with a final record):
#   line (index into the jsonl), s (engine shot id), ok (tl2s acceptance), and for the ok rows: est, F, gX, gZ, pwX, pwZ
import sys, json, time, os
import numpy as np
PROTOSIM = os.environ.get('PROTOSIM_ROOT', '@QCAT_ROOT@/root/home/claude/work/protosim')
for cand in (PROTOSIM, '@QCAT_ROOT@/root/home/claude/work/protosim'):
    if os.path.isdir(cand):
        sys.path.insert(0, cand); break
from post.soft import SoftAnalyzer
from post.liftgap import LiftGap2
from post.liftgap_t import decode_with_extras, rows_for
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from liftgap_h import TransientExtrasH
from post.decoders import fidelity
pir, shots_file, LAMQ, f1arg, outp = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5]
t0 = time.time()
A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
mX, mZ = A.m['X'], A.m['Z']
lgX = mX.ilp
lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
PURE = int(os.environ.get("R7H_PURE", "1")) == 1
RS = 1.0
if len(sys.argv) > 6 and sys.argv[6].startswith('rep='):
    RS = float(sys.argv[6][4:])          # weight factor of the repeated-series configurations
    if RS == 0:
        PURE = False
TE = TransientExtrasH(pir, lgZ, mZ, LAMQ, kappa=0.2, scale=1.0, pure=PURE, rep_scale=RS)
def enc(k):
    return json.dumps([k[0], k[1]], default=lambda o: list(o))
# line index and shot id of the rows SoftAnalyzer.load keeps
lines = []; sids = []
with open(shots_file) as fh:
    for li, l in enumerate(fh):
        d = json.loads(l)
        if d.get('st') in ('accepted', 'completed') and 'fin' in d:
            lines.append(li); sids.append(d['s'])
sh = A.load(shots_file); ok = sh['ok']; idx = np.flatnonzero(ok)
assert len(ok) == len(lines)
Dok = sh['D'][idx]
if f1arg.startswith('fit:') or f1arg.startswith('fitonly:'):
    TE.fit(Dok)
    json.dump({'f1': {enc(k): v for k, v in TE.f1.items()}, 'n': TE.n_fit}, open(f1arg.split(':', 1)[1], 'w'))
    if f1arg.startswith('fitonly:'):
        print('fitted on %d accepted of %d kept rows' % (len(idx), len(lines))); sys.exit(0)
else:
    d = json.load(open(f1arg))
    keys = {enc(ks): ks for dd, ks in TE.det_ks.items()}
    TE.f1 = {keys[k]: v for k, v in d['f1'].items() if k in keys}
    TE.n_fit = d['n']
res = dict(line=np.array(lines, dtype=np.int64), s=np.array(sids, dtype=np.int64), ok=ok)
if len(idx):
    dec = A.decode(sh, only=ok)
    sX = mX.syndromes(Dok); sZ = mZ.syndromes(Dok)
    _, pwX = lgX.soft_decode(sX)
    pZ0, gZ0 = lgZ.decode(sZ)
    exs = [TE.extras(Dok[i]) for i in range(len(idx))]
    pZ, gZ, pwZ = decode_with_extras(lgZ, rows_for(lgZ, sZ), exs)
    F = fidelity(sh['psi'][idx], dec['a'][idx], dec['b'][idx] ^ pZ0 ^ pZ)
    res.update(est=0.75 * pwX + pwZ, F=F, gX=dec['gX'][idx], gZ=gZ, pwX=pwX, pwZ=pwZ)
else:
    for k in ('est', 'F', 'gX', 'gZ', 'pwX', 'pwZ'):
        res[k] = np.zeros(0)
np.savez(outp, **res)
nb = int((res['F'] < 1 - 1e-6).sum()) if len(idx) else 0
print('kept %d accepted %d failures %d (%.0fs)' % (len(lines), len(idx), nb, time.time() - t0))
