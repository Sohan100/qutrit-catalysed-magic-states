"""Light-shot rule W <= 30 for the recovered shots of s_dec.py (agent R3S): s_dec.py skips the exact Z decode of a
recovered shot whose X-sector minimum weight exceeds 20; this supplement decodes those with 20 < W_X <= 30 (same
logic: BP bounds, DELTA pruning, exact marginalization over the extras) and writes the W <= 30 score est30
(0.75 min(pwX,.5) + min(pwZ,.5) + est_cat, inf unless both sectors' lightest weights are <= 30 and est30 < 1e-2) with
the fidelity after the correction.
    python3 s_w30.py <pir> <shots.jsonl> <q> <post.pkl> <dec.npz> <tables_dir> <out.npz>"""
import math, os, sys, time, pickle
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); import r4env  # noqa: E402,F401  (protosim tree on the cloud or the laptop)
sys.path.insert(0, HERE)
import mtables  # noqa: E402,F401
from post.bbpass import BBPass  # noqa: E402
from post.decoders import fidelity  # noqa: E402
from shots import load_rows_sel  # noqa: E402
from s_dec import Exact, lse, summ  # noqa: E402

pir, shots_file, q, fpost, fdec, tdir, out = sys.argv[1:8]
q = float(q)
DELTA, ECAP, WL, SKIP = 16.0, 1e-2, 30.0, 30.0
t0 = time.time()
post = pickle.load(open(fpost, 'rb'))
infos = post['infos']
d = dict(np.load(fdec))
rec = d['idx_rec']
n = len(rec)
WX, ZX = d['wX'], d['zX']
Zc, Wmin, zdone = d['zZ'].copy(), d['wZ'].copy(), d['zdone'].copy()
pX, pwX = summ(ZX)
est_cat = d['est_cat']
todo = np.flatnonzero(~zdone & (WX.min(axis=1) <= WL) & (d['bbest'] <= SKIP) &
                      (0.75 * np.minimum(pwX, .5) + est_cat < ECAP))
print('recovered %d, Z not decoded %d, to decode for W <= 30: %d' % (n, (~zdone).sum(), len(todo)), flush=True)
P = BBPass(pir, lam_q=q, verbose=False, table_dir=tdir)
A = P.A
dZ = A.dec['Z']
rr = load_rows_sel(shots_file, A.ndet, len(A.outer['data_ids']), rec)
pos = np.searchsorted(rr['row'], rec)
assert np.array_equal(rr['row'][pos], rec)
fx, fz, psi = rr['fx'][pos], rr['fz'][pos], rr['psi'][pos]
sZ = A.syndromes('Z', rr['D'][pos][todo])[:, dZ.keep]
exZ = Exact(P, 'Z', SKIP)
for m, k in enumerate(todo):
    i = int(rec[k])
    vs = [(sZ[m], 0.0, 0)]
    for nodes, tl, wlog, x in infos[i]['extras']:
        s2 = sZ[m].copy()
        if len(nodes):
            s2[np.asarray(nodes, np.int64)] ^= 1
        vs.append((s2, math.log(max(x, 1e-300)), (int(tl) >> 1) & 1))
    bnd = np.empty(len(vs))
    for v, (s2, lx, o) in enumerate(vs):
        e = P.bp['Z'].decode(s2)
        x0 = np.flatnonzero(e)
        bnd[v] = (float(dZ.w[x0].sum()) if dZ.check(s2, x0, int(dZ.L[x0].sum() % 2)) else 1e9) - lx
    keep = np.flatnonzero(bnd <= bnd.min() + DELTA)
    lead = int(np.argmin(bnd))
    Zc[k] = -math.inf
    Wmin[k] = math.inf
    for v in keep:
        s2, lx, o = vs[v]
        w, z = exZ(s2, refine=(v == lead))
        for c in (0, 1):
            Zc[k, c] = lse(Zc[k, c], lx + z[c ^ o])
            Wmin[k, c] = min(Wmin[k, c], w[c ^ o] - lx)
    zdone[k] = True
pZ, pwZ = summ(np.where(np.isfinite(Zc), Zc, 0.0))
a_ = (fx[:, A.zbar_pos].sum(axis=1) % 2) ^ pX
b_ = (fz[:, A.xbar_pos].sum(axis=1) % 2) ^ pZ
F30 = fidelity(psi, a_, b_)
light30 = zdone & (WX.min(axis=1) <= WL) & (Wmin.min(axis=1) <= WL)
est30 = 0.75 * np.minimum(pwX, .5) + np.minimum(pwZ, .5) + est_cat
est30 = np.where(light30 & (est30 < ECAP), est30, np.inf)
# shots already accepted under W <= 20 keep their decode (same Z result), only the new ones change
same = np.isfinite(d['est'])
assert np.allclose(est30[same], d['est'][same], rtol=1e-9, atol=1e-15), 'W20 shots changed'
d.update(est30=est30, F30=F30, light30=light30, zdone30=zdone, wZ30=Wmin, pwZ30=pwZ)
np.savez(out, **d)
bad = F30 < 1 - 1e-6
print('W <= 30: accepted %d (W <= 20: %d), new %d with %d failures; total %.0fs' % (
    np.isfinite(est30).sum(), same.sum(), (np.isfinite(est30) & ~same).sum(), (np.isfinite(est30) & ~same & bad).sum(),
    time.time() - t0))
