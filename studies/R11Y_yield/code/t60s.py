# R11Y: t60t (tl2s policy, X LiftGap2, Z LiftGap2 + transients) decoding only a subset of the production rows of a
# union record; the transient table is fitted on all production rows of the record, as t60t does.
#   python3 t60s.py <pir> <union jsonl> <n_total> <added.json> <out.npz>
import sys, json, time, numpy as np
sys.path.insert(0, '.')
from post.soft import SoftAnalyzer
from post.liftgap import LiftGap2
from post.liftgap_t import TransientExtras, decode_with_extras, rows_for
from post.decoders import fidelity
path, shots_file, n_total, addf, outp = sys.argv[1], sys.argv[2], int(sys.argv[3]), sys.argv[4], sys.argv[5]
LAMQ = float(sys.argv[6]) if len(sys.argv) > 6 else 1.4e-5
t0 = time.time()
A = SoftAnalyzer(path, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
mX, mZ = A.m['X'], A.m['Z']
lgX = mX.ilp
lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
TE = TransientExtras(path, lgZ, mZ, LAMQ, kappa=0.2, scale=1.0)
sh = A.load(shots_file); ok = sh['ok']
TE.fit(sh['D'][ok])
pos = np.array(sorted(a['pos'] for a in json.load(open(addf))['added']), dtype=np.int64)
pos = pos[ok[pos]]
sel = np.zeros(len(ok), bool); sel[pos] = True
dec = A.decode(sh, only=sel)
Dk = sh['D'][pos]
sX = mX.syndromes(Dk); sZ = mZ.syndromes(Dk)
_, pwX = lgX.soft_decode(sX)
exs = [TE.extras(Dk[i]) for i in range(len(pos))]
Xz = rows_for(lgZ, sZ)
pZ, gZ, pwZ = decode_with_extras(lgZ, Xz, exs)
pZ0, gZ0 = lgZ.decode(sZ)
a = dec['a'][pos]; b = dec['b'][pos] ^ pZ0 ^ pZ
F = fidelity(sh['psi'][pos], a, b) if len(pos) else np.zeros(0)
np.savez(outp, pos=pos, gX=dec['gX'][pos], gZ=gZ, F=F, pwX=pwX, pwZ=pwZ, n_ok=int(ok.sum()), n_rows=len(ok))
print('rows %d ok %d subset %d: failures %d (%.0fs)' % (len(ok), ok.sum(), len(pos), int((1 - F > 1e-6).sum()), time.time() - t0))
