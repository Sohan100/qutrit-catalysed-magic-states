"""Single-fault census of the set-2a candidate (agent R3S): outer decode of the recovered fault shots of s_post.py with
the s_dec.py logic (X: production decode; Z: exact marginalization over the dephasing extras, BP-bound pruning, light-
shot rule W <= 20, total est < 1e-2), deduplicated: shots with the same X syndrome, Z syndrome and extras list get the
same decode, so each distinct input is decoded once.  F is the exact engine fidelity of each fault shot after the
correction.  Census verdict: no accepted recovered shot with 1 - F > 1e-6.
    python3 census_dec.py <pir> <single.jsonl> <q> <post.pkl> <faults.json> <tables_dir> <out.npz>"""
import math, os, sys, time, pickle, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); import r4env  # noqa: E402,F401  (protosim tree on the cloud or the laptop)
sys.path.insert(0, HERE)
import mtables  # noqa: E402,F401
from post.bbpass import BBPass  # noqa: E402
from post.decoders import fidelity  # noqa: E402
from shots import load_rows  # noqa: E402
from s_dec import Exact, lse, summ  # noqa: E402

pir, shots_file, q, fpost, ffaults, tdir, out = sys.argv[1:8]
q = float(q)
DELTA, ECAP, WL, SKIP = 16.0, 1e-2, 20.0, 30.0
t0 = time.time()
post = pickle.load(open(fpost, 'rb'))
res, rec, infos = post['res'], post['rec'], post['infos']
faults = json.load(open(ffaults))
P = BBPass(pir, lam_q=q, verbose=False, table_dir=tdir)
A = P.A
r = load_rows(shots_file, A.ndet, len(A.outer['data_ids']))
assert r['D'].shape[0] == res['n_rows']
Dr = r['D'][rec]
sX = A.syndromes('X', Dr)[:, A.dec['X'].keep]
sZ = A.syndromes('Z', Dr)[:, A.dec['Z'].keep]
dZ = A.dec['Z']
n = len(rec)
keys = []
for k, i in enumerate(rec):
    ex = tuple((tuple(np.asarray(nd).tolist()), int(tl), float(x)) for nd, tl, wl, x in infos[int(i)]['extras'])
    keys.append((sX[k].tobytes(), sZ[k].tobytes(), ex))
uniq = {}
rep = np.empty(n, np.int64)
for k, key in enumerate(keys):
    rep[k] = uniq.setdefault(key, k)
reps = np.unique(rep)
print('init %.0fs; recovered fault shots %d, distinct decode inputs %d' % (time.time() - t0, n, len(reps)), flush=True)
exZ = Exact(P, 'Z', SKIP)
WX = np.zeros((n, 2)); ZX = np.zeros((n, 2))
Zc = np.full((n, 2), -math.inf); Wmin = np.full((n, 2), math.inf)
zdone = np.zeros(n, bool)
wx, zx = P.decode_sector('X', sX[reps], check=0.0, rng=None, skip_w=SKIP)
WX[reps] = wx; ZX[reps] = zx
for k in reps:
    i = int(rec[k])
    vs = [(sZ[k], 0.0, 0)]
    for nodes, tl, wlog, x in infos[i]['extras']:
        s2 = sZ[k].copy()
        if len(nodes):
            s2[np.asarray(nodes, np.int64)] ^= 1
        vs.append((s2, math.log(max(x, 1e-300)), (int(tl) >> 1) & 1))
    bnd = np.empty(len(vs))
    for v, (s2, lx, o) in enumerate(vs):
        e = P.bp['Z'].decode(s2)
        x0 = np.flatnonzero(e)
        bnd[v] = (float(dZ.w[x0].sum()) if dZ.check(s2, x0, int(dZ.L[x0].sum() % 2)) else 1e9) - lx
    if WX[k].min() > WL or bnd.min() > SKIP:
        continue
    keep = np.flatnonzero(bnd <= bnd.min() + DELTA)
    lead = int(np.argmin(bnd))
    for v in keep:
        s2, lx, o = vs[v]
        w, z = exZ(s2, refine=(v == lead))
        for c in (0, 1):
            Zc[k, c] = lse(Zc[k, c], lx + z[c ^ o])
            Wmin[k, c] = min(Wmin[k, c], w[c ^ o] - lx)
    zdone[k] = True
WX, ZX, Zc, Wmin, zdone = WX[rep], ZX[rep], Zc[rep], Wmin[rep], zdone[rep]
pX, pwX = summ(ZX)
pZ, pwZ = summ(np.where(np.isfinite(Zc), Zc, 0.0))
a_ = (r['fx'][rec][:, A.zbar_pos].sum(axis=1) % 2) ^ pX
b_ = (r['fz'][rec][:, A.xbar_pos].sum(axis=1) % 2) ^ pZ
F = fidelity(r['psi'][rec], a_, b_)
est_cat = np.array([infos[int(i)]['est_cat'] for i in rec])
light = zdone & (WX.min(axis=1) <= WL) & (Wmin.min(axis=1) <= WL)
est = 0.75 * np.minimum(pwX, .5) + np.minimum(pwZ, .5) + est_cat
acc = light & (est < ECAP)
bad = F < 1 - 1e-6
fl = [faults[int(r['s'][i])] for i in rec]
np.savez(out, idx_rec=rec, F=F, est=np.where(acc, est, np.inf), est_cat=est_cat, pwX=pwX, pwZ=pwZ, light=light, acc=acc,
         fault_loc=np.array([f[0] for f in fl]), fault_k=np.array([f[1] for f in fl]), fault_op=np.array([f[2] for f in fl]),
         fault_tick=np.array([f[3] for f in fl]))
print('decoded %d distinct inputs (%d exact Z decodes) in %.0fs' % (len(reps), exZ.n, time.time() - t0))
print('recovered fault shots %d: accepted %d (light %d), accepted with 1 - F > 1e-6: %d; F = 1/2 or worse among all '
      'recovered %d; max est among accepted %.3g' % (n, acc.sum(), light.sum(), (acc & bad).sum(), bad.sum(),
                                                     est[acc].max() if acc.any() else 0))
if (acc & bad).any():
    for k in np.flatnonzero(acc & bad)[:20]:
        print('   FAIL fault', fl[k], 'est %.3g est_cat %.3g pwX %.3g pwZ %.3g F %.4f' % (est[k], est_cat[k], pwX[k], pwZ[k], F[k]))
by = {}
for k in range(n):
    o = fl[k][2]
    a = by.setdefault(o, [0, 0, 0])
    a[0] += 1; a[1] += int(acc[k]); a[2] += int(acc[k] & bad[k])
print('by op [recovered, accepted, accepted failures]:', by)
