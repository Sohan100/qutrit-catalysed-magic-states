# Agent R7H: production pass decoder (R7F dec_is.py) whose outer Z decoder also knows the hidden single crossings.
# A catalyst transient that one check instance sees once, with that detection masked (probability m = mfac * f1), leaves
# no catalyst trace but dephases the outer Z sector (Z on the controls of the CC layers it covered, per revealed
# segment).  Every single-element configuration of the production transient table becomes a global hyper element of
# the Z decoder with probability p(config) * outcome weight * m, merged by outer signature.  The production transient
# extras (visible deviations) are unchanged.  Hyper elements enter an explanation at most once and only when they touch
# a fired detector, so shots without such a signature keep their est.
#   python dec_s.py <pir> <shots.jsonl> <q> <f1.json> <out.npz> [mfac=0.5] [sc=1]
import sys, json, time, os, copy, math
from collections import defaultdict
import numpy as np
PROTOSIM = os.environ.get('PROTOSIM_ROOT', '@QCAT_ROOT@/root/home/claude/work/protosim')
for cand in (PROTOSIM, '@QCAT_ROOT@/root/home/claude/work/protosim'):
    if os.path.isdir(cand):
        sys.path.insert(0, cand); break
from post.soft import SoftAnalyzer
from post.liftgap import LiftGap2, _pair_dp, INF
from post.liftgap_t import TransientExtras, decode_with_extras, rows_for
from post.decoders import fidelity
pir, shots_file, LAMQ, f1arg, outp = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4], sys.argv[5]
mfac, sc = 0.5, 1.0
for a in sys.argv[6:]:
    if a.startswith('mfac='):
        mfac = float(a[5:])
    elif a.startswith('sc='):
        sc = float(a[3:])
t0 = time.time()
A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
mX, mZ = A.m['X'], A.m['Z']
lgX = mX.ilp
lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
TE = TransientExtras(pir, lgZ, mZ, LAMQ, kappa=0.2, scale=1.0)


def enc(k):
    return json.dumps([k[0], k[1]], default=lambda o: list(o))


d = json.load(open(f1arg))
keys = {enc(ks): ks for dd, ks in TE.det_ks.items()}
TE.f1 = {keys[k]: v for k, v in d['f1'].items() if k in keys}
TE.n_fit = d['n']
# composite (hidden single crossing) mechanisms
comp = defaultdict(float)
for ct, segd in TE.T.items():
    if len(ct) != 1:
        continue
    (c,) = tuple(ct)
    m = mfac * TE.f1.get(c, 0.5 / TE.n_fit)
    for segs, p in segd.items():
        for nodes, t, w in TE._outcome_sigs(segs):
            if not nodes and t == 0:
                continue
            comp[(nodes, t)] += p * w * m * sc
lgS = copy.copy(lgZ)
lgS.mech = dict(lgZ.mech)
new = [(sorted(int(x) for x in k[0]), int(k[1]), v) for k, v in comp.items() if k[0]]
pure = [(int(k[1]), v) for k, v in comp.items() if not k[0]]
L = max([lgZ.Hdet.shape[1]] + [len(n) for n, _, _ in new])
H0 = len(lgZ.Hw)
Hdet = np.zeros((H0 + len(new), L), dtype=np.int64); Hdet[:H0, :lgZ.Hdet.shape[1]] = lgZ.Hdet[:H0]
Hlen = np.concatenate([lgZ.Hlen[:H0], np.array([len(n) for n, _, _ in new], dtype=np.int64)])
Ht = np.concatenate([lgZ.Ht[:H0], np.array([t for _, t, _ in new], dtype=np.int64)])
pp = np.array([min(max(v, 1e-300), 0.5 - 1e-12) for _, _, v in new])
Hw = np.concatenate([lgZ.Hw[:H0], np.log((1 - pp) / pp)])
Hx = np.concatenate([lgZ.Hx[:H0], pp / (1 - pp)])
for i, (n, t, v) in enumerate(new):
    Hdet[H0 + i, :len(n)] = n
lgS.Hdet, lgS.Hlen, lgS.Ht, lgS.Hw, lgS.Hx = Hdet, Hlen, Ht, Hw, Hx
C = lgZ.C.copy()
for i in range(H0, len(Hw)):
    dd = Hdet[i, :Hlen[i]].copy()
    if len(dd) > lgS.maxn:
        continue
    G2 = _pair_dp(dd, len(dd), lgS.Dp, lgS.DB, C)
    for s_ in range(1, 4):
        C[s_] = min(C[s_], Hw[i] + G2[s_ ^ Ht[i]])
for t, v in pure:
    v = min(max(v, 1e-300), 0.5 - 1e-12)
    C[t] = min(C[t], math.log((1 - v) / v))
    key = ((), t >> 1, t & 1)
    lgS.mech[key] = lgS.mech.get(key, 0.0) + v
lgS.C = C
lgS._soft = None
lgS.cache = {}
lines = []; sids = []
with open(shots_file) as fh:
    for li, l in enumerate(fh):
        dd = json.loads(l)
        if dd.get('st') in ('accepted', 'completed') and 'fin' in dd:
            lines.append(li); sids.append(dd['s'])
sh = A.load(shots_file); ok = sh['ok']; idx = np.flatnonzero(ok)
assert len(ok) == len(lines)
Dok = sh['D'][idx]
res = dict(line=np.array(lines, dtype=np.int64), s=np.array(sids, dtype=np.int64), ok=ok)
if len(idx):
    dec = A.decode(sh, only=ok)
    sX = mX.syndromes(Dok); sZ = mZ.syndromes(Dok)
    _, pwX = lgX.soft_decode(sX)
    pZ0, gZ0 = lgZ.decode(sZ)
    exs = [TE.extras(Dok[i]) for i in range(len(idx))]
    pZ, gZ, pwZ = decode_with_extras(lgS, rows_for(lgS, sZ), exs)
    F = fidelity(sh['psi'][idx], dec['a'][idx], dec['b'][idx] ^ pZ0 ^ pZ)
    res.update(est=0.75 * pwX + pwZ, F=F, gX=dec['gX'][idx], gZ=gZ, pwX=pwX, pwZ=pwZ)
else:
    for k in ('est', 'F', 'gX', 'gZ', 'pwX', 'pwZ'):
        res[k] = np.zeros(0)
np.savez(outp, **res)
nb = int((res['F'] < 1 - 1e-6).sum()) if len(idx) else 0
print('composites %d (pure %d, total prob %.2e); kept %d accepted %d failures %d (%.0fs)' % (
    len(new), len(pure), sum(comp.values()), len(lines), len(idx), nb, time.time() - t0))
