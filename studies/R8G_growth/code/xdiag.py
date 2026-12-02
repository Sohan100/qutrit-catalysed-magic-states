# Diagnose growth X-sector failures of campaign chunks on the machine that grew them (agent R8G_growth).
# Regenerates the growth detectors of the failing shots with the campaign seeds (stim streams differ between Windows and
# Linux, so this runs as a worker job), checks them against the g3m npz, extracts the actual growth faults by stepping
# the stim circuit, decodes the X sector with the production split decoder and with a wider hand-over enumeration,
# decomposes the best explanation of each class, and lists the pass faults from an engine replay with logf=1.
#   python xdiag.py <campaign dir> <design rx> <noise> <p> <q> <seed> <i1,i2,..> <out.json> [nshots]
import sys, os, json, time, gzip, subprocess, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r8paths as RP
cdir, dx, noise, p, q, seed, ilist, outp = sys.argv[1:9]
seed = int(seed); q = float(q)
ilist = [int(x) for x in ilist.split(',')]
os.environ['R2M_PIRDIR'] = '%s/pir_s%d' % (cdir, seed)
sys.path.insert(0, RP.R2MA)
import g3m  # noqa: E402
work = RP.WORK + '/xdiag_%d' % seed
os.makedirs(work, exist_ok=True)
g3m.setup_work(work)
import common as C
import g3run, sample, zsplit_t
import stim
from post.decoders import fidelity
from post.liftgap import INF
t0 = time.time()
P = g3run.Point(dx, noise, p, q)
mgx, selx = P.GD['X']
XSW = zsplit_t.ZSplitT(P.A, P.IM['X'], mgx, selx, P.oi, P.A.m['X'].ilp, None, soft=False, sector='X')
A = P.A
tag = '%s/%s.%s.%s.s%d' % (cdir, dx, noise, p, seed)
jl, tmp = C.plain_jsonl(tag)
sh, fin = g3m.lean_load(A, jl)
idx = np.flatnonzero(sh['ok'])
gz = np.load(tag + '.g3m.npz')
assert np.array_equal(gz['idx'], idx), 'ok set differs from the g3m npz'
print('models and load %.0fs, %d ok' % (time.time() - t0, len(idx)), flush=True)
G = P.G
sc = sample._circ(G)
nS = G.R0 * G.C0
gseed = seed * 7 + 1
# local qubit -> label
lab = {}
for rc, qq in G.q.items():
    lab[qq] = 'd%d_%d' % rc
NOISE = ('DEPOLARIZE1', 'DEPOLARIZE2', 'X_ERROR', 'Z_ERROR')


def regen(i, fx, fz, step=False):
    k, bit = i // 4096, i % 4096
    B = 4096
    sim = stim.FlipSimulator(batch_size=B, disable_stabilizer_randomization=True, num_qubits=G.nq_local,
                             seed=int(gseed) * 1000003 + k)
    sim.do(G.prep)
    mx = np.zeros((nS, B), bool); mz = np.zeros((nS, B), bool)
    mx[:, bit] = fx.astype(bool); mz[:, bit] = fz.astype(bool)
    if mx.any():
        sim.broadcast_pauli_errors(pauli='X', mask=mx)
    if mz.any():
        sim.broadcast_pauli_errors(pauli='Z', mask=mz)
    faults = []
    if not step:
        sim.do(sc)
    else:
        tick = 1
        for j, inst in enumerate(sc):
            if inst.name == 'TICK':
                tick += 1
            if inst.name in NOISE:
                before = sim.peek_pauli_flips(instance_index=bit)
                sim.do(inst)
                after = sim.peek_pauli_flips(instance_index=bit)
                dps = before * after
                for qq in range(len(dps)):
                    v = dps[qq]
                    if v:
                        faults.append([j, tick, inst.name, int(qq), lab.get(qq, 'anc%d' % qq), '_XYZ'[v]])
            else:
                sim.do(inst)
    det = sim.get_detector_flips()[:, bit].astype(np.uint8)
    obs = sim.get_observable_flips()[:, bit].astype(np.uint8)
    return det, obs, faults


def handover(s, D, I):
    IM = P.IM[s]; m = A.m[s]
    msyn = m.syndromes(D)
    if m.flag_cols:
        msyn[:, m.flag_cols] = 0
    gsyn = I[:, IM.sel].copy(); iv = gsyn[:, IM.g_cols].copy()
    msyn[:, IM.final_cols] = iv; gsyn[:, IM.g_cols] = 0
    return IM.infer(msyn, gsyn), iv


def split_weights(D, I, Jrows):
    """per J row: (wp0, wp1, wg0, wg1) of the split decoder (pass LiftGap2 per class, growth matching per class)"""
    m, IM, lg = XSW.m, XSW.IM, XSW.lg
    nv = Jrows.shape[0]
    msyn = m.syndromes(D)
    if m.flag_cols:
        msyn[:, m.flag_cols] = 0
    gs = I[:, XSW.gsel].copy(); iv = gs[:, IM.g_cols].copy()
    Gm = np.repeat(gs, nv, axis=0); Gm[:, IM.g_cols] = Jrows
    gd = XSW.gdec
    X = np.zeros((nv, gd.gap_nd + 1), dtype=np.uint8); X[:, :gd.gap_nd] = Gm
    _, w0 = gd.gap_decoder.decode_batch(X, return_weights=True)
    X[:, gd.gap_nd] = 1
    _, w1 = gd.gap_decoder.decode_batch(X, return_weights=True)
    sT = ((Gm.astype(np.int64) @ gd.gap_T.astype(np.int64)) % 2).astype(np.uint8)
    wg = np.empty((nv, 2)); wg[:, 0] = np.where(sT == 0, w0, w1); wg[:, 1] = np.where(sT == 0, w1, w0)
    Mrow = np.repeat(msyn, nv, axis=0); Mrow[:, IM.final_cols] = iv ^ Jrows
    Xp = Mrow[:, XSW.cols]
    if not XSW.lam_in:
        Xp = np.concatenate([Xp, np.zeros((nv, 1), dtype=np.uint8)], axis=1)
    wp = np.array([lg.weights(np.ascontiguousarray(Xp[v])) for v in range(nv)], float)
    return wp, wg


# engine replay with fault logging (deterministic engine): pass fault lists of the failing rows
pir = C.pir_path(dx, noise, p).replace('\\', '/')
nshots = int(sys.argv[9]) if len(sys.argv) > 9 else int(json.load(open(tag + '.engine.json'))['agg']['shots'])
eng = RP.ENGINE
rp = work + '/replay.jsonl'
t1 = time.time()
subprocess.run([eng, pir, 'direct', 'shots=%d' % nshots, 'seed=%d' % seed, 'abort=1', 'logf=1', 'out=' + rp],
               check=True, stdout=subprocess.DEVNULL, cwd=os.path.dirname(pir))
want = {int(idx[i]): i for i in ilist}
fls = {}
with open(rp) as fh:
    kk = 0
    for l in fh:
        d = json.loads(l)
        if d.get('st') in ('accepted', 'completed') and 'fin' in d:
            if kk in want:
                fls[want[kk]] = d
            kk += 1
print('engine replay %.0fs' % (time.time() - t1), flush=True)
sys.path.insert(0, RP.R7F)
from fam import locmap
lm = locmap(pir)
meta = json.load(open(pir[:-4] + '.meta.json'))
ntick = len(meta['tick_orig']) if 'tick_orig' in meta else None
odata = json.load(open(pir[:-4] + '.outer.json'))['data_ids']
res = []
for i in ilist:
    r = int(idx[i])
    D = sh['D'][r][None, :]; fx = sh['fx'][r]; fz = sh['fz'][r]; psi = sh['psi'][r][None, :]
    det, obs, _ = regen(i, fx, fz)
    det2, obs2, gfaults = regen(i, fx, fz, step=True)
    same_step = bool(np.array_equal(det, det2) and np.array_equal(obs, obs2))
    nfg_ok = int(det.sum()) == int(gz['nfg'][i])
    mZl, mXl = P.oi.m_last(D, fx[None, :], fz[None, :])
    I = sample.apply_refs(G, det[None, :], mZl, mXl)
    uX, ivX = handover('X', D, I)
    pX, gX, info = XSW.decode(D, I, uX, exs=[[]])
    aX = int(obs[0] ^ pX[0])
    K = P.IM['X'].K
    base = uX[0].copy()
    Js = [base.copy()]
    for rr in range(1, 4):
        for S in itertools.combinations(range(K), rr):
            J = base.copy(); J[list(S)] ^= 1; Js.append(J)
    Js = np.array(Js, dtype=np.uint8)
    wp, wg = split_weights(D, I, Js)
    tot0 = np.minimum(wp[:, 0] + wg[:, 0], wp[:, 1] + wg[:, 1])
    tot1 = np.minimum(wp[:, 0] + wg[:, 1], wp[:, 1] + wg[:, 0])
    j0, j1 = int(np.argmin(tot0)), int(np.argmin(tot1))
    W0, W1 = float(tot0[j0]), float(tot1[j1])
    # true X class: the residual a* that gives the higher fidelity with the production Z decision of the npz
    def _wd(W):
        W = np.where(np.isfinite(W), W, 1e300)
        return (W[:, 1] < W[:, 0]).astype(np.uint8)
    bZ = (gz['obsZ'][i:i + 1] ^ _wd(gz['WpZ'][i:i + 1])).astype(np.uint8)
    f0 = fidelity(psi, np.zeros(1, np.uint8), bZ)[0]; f1 = fidelity(psi, np.ones(1, np.uint8), bZ)[0]
    astar = int(f1 > f0)
    true_c = int(obs[0] ^ astar)   # a = obs ^ pred, correct when a = a*
    def parts(j, c):
        a = (wp[j, 0] + wg[j, c], 0, c); b = (wp[j, 1] + wg[j, 1 - c], 1, 1 - c)
        best = min(a, b)
        return dict(J_flip=[int(t) for t in np.flatnonzero(Js[j] ^ base)], w=float(best[0]), c_pass=best[1], c_growth=best[2],
                    wp=float(wp[j, best[1]]), wg=float(wg[j, best[2]]))
    fl = fls.get(i, {}).get('fl', [])
    pf = []
    for f in fl:
        t, op, tg, rate = lm[f[0]]
        pf.append([int(f[0]), int(t), op, [int(x) for x in tg], [int(x) for x in f[1:]]])
    res.append(dict(i=i, row=r, nfg=int(det.sum()), nfg_npz=int(gz['nfg'][i]), nfg_ok=nfg_ok, step_same=same_step,
                    gX=float(gX[0]), gX_npz=float(gz['gX'][i]), W=[float(x) for x in info['W'][0]], nvar=int(info['nvar'][0]),
                    aX=aX, obsX=int(obs[0]), F_x_fail=bool(aX != astar), F_npz=float(gz['F'][i]),
                    ivX=''.join(map(str, ivX[0])), uX=''.join(map(str, base)),
                    wide=dict(W0=W0, W1=W1, pred=int(W1 < W0), gap=abs(W1 - W0) * 10 / np.log(10), best0=parts(j0, 0), best1=parts(j1, 1)),
                    true_class=true_c, growth_faults=gfaults, pass_faults=pf, pass_nf=len(fl)))
    print(json.dumps({k: v for k, v in res[-1].items() if k not in ('growth_faults', 'pass_faults')}), flush=True)
json.dump(dict(dx=dx, seed=seed, res=res, odata=odata), open(outp, 'w'))
if tmp:
    os.remove(jl)
os.remove(rp)
print('done %.0fs' % (time.time() - t0))
