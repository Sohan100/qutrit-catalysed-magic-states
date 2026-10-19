# Forced joint pass-growth chain cores (family J), one chunk end to end (agent R8G_growth).
# Each shot holds one J core (gfamJ.py / famj.py), drawn with probability beta_k R(S) / R_k: its pass part is forced
# in the engine (forcemulti, natural background, fault log), its growth part is injected in the growth, where every
# other location is drawn explicitly (as gforce.py).  The production joint X decoder (XSW) decides; 1 - F with the Z
# residual zero; weight w = 1 / sum_k beta_k N_k(x) / R_k with N_k counted on all logged pass faults and fired growth
# components.  Output per catalyst-accepted shot: s, w, gX, X residual, 1 - F, N4, N5; n_total.
#   python3 gjoint.py <design rx> <noise> <p> <q> <pirdir> <D> <gfam npz> <jfam json> <J4=a,J5=b> <n> <seed> <out prefix>
import sys, os, json, time, subprocess
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r8paths as RP
dx, noise, p, q, pirdir, D_, gfz, jfj, betas, n, seed, pre = sys.argv[1:13]
D_ = int(D_); n = int(n); seed = int(seed)
os.environ['R2M_PIRDIR'] = pirdir
sys.path.insert(0, RP.R2MA)
import g3m  # noqa: E402
work = os.path.join(RP.WORK, 'gjoint_%d' % os.getpid())
os.makedirs(work, exist_ok=True)
g3m.setup_work(work)
import common as C
import growth, interface, passdec, zsplit_t, g3run, sample
import stim
from post.decoders import fidelity
from fam_r7h import locmap
from famj import JFam
t0 = time.time()
pir = os.path.abspath(C.pir_path(dx, noise, p)).replace('\\', '/')
pre = os.path.abspath(pre).replace('\\', '/')
log = open(pre + '.gjoint.log', 'a')
GF = np.load(gfz)
J = JFam(json.load(open(jfj)), GF)
beta = {int(kv.split('=')[0][1:]): float(kv.split('=')[1]) for kv in betas.split(',')}
sb = sum(beta.values()); beta = {k: v / sb for k, v in beta.items()}
lm = locmap(pir)
rng = np.random.default_rng(seed)
# 1. cores
if not os.path.exists(pre + '.gparts.json'):
    ks = sorted(beta)
    fam = np.array(ks)[rng.choice(len(ks), size=n, p=[beta[k] for k in ks])]
    gparts = []
    with open(pre + '.force', 'w') as ff:
        for k in fam:
            pp, gg = J.sample(rng, int(k))
            for f in pp:
                ar = 2 if lm[f[0]][1] in ('QDEP2', 'TDEP2', 'HDEP2') else 1
                ff.write('@%d %s\n' % (f[0], ' '.join(str(v) for v in f[1:1 + 2 * ar])))
            ff.write('%\n')
            gparts.append(gg)
    json.dump(dict(fam=[int(x) for x in fam], g=gparts), open(pre + '.gparts.json', 'w'))
    log.write('cores %.0fs\n' % (time.time() - t0)); log.flush()
gp = json.load(open(pre + '.gparts.json'))
# 2. engine
if not os.path.exists(pre + '.engine.json'):
    with open(pre + '.engine.json.tmp', 'w') as fo:
        subprocess.run([RP.ENGINE, pir, 'direct', 'shots=%d' % n, 'seed=%d' % seed, 'abort=1', 'logf=1',
                        'forcemulti=' + pre + '.force', 'per=1', 'out=' + pre + '.jsonl'], check=True, stdout=fo,
                       stderr=log, cwd=os.path.dirname(pir))
    os.replace(pre + '.engine.json.tmp', pre + '.engine.json')
    log.write('engine %.0fs\n' % (time.time() - t0)); log.flush()
# 3. accepted rows
A = passdec.make_analyzer(pir, float(q))
oi = C.OuterInfo(pir)
G = growth.Growth(oi.R, oi.C, D_, 5, noise, float(GF['p']))
IMX = interface.InterfaceMatcher('X', A.m['X'], G, oi)
circ, sel = G.standalone_circuit('X')
XSW = zsplit_t.ZSplitT(A, IMX, g3run._gapm(circ), np.array(sel, dtype=np.int64), oi, A.m['X'].ilp, None, soft=False,
                       sector='X')
sh, _ = g3m.lean_load(A, pre + '.jsonl')
sid, fls = [], []
with open(pre + '.jsonl') as fh:
    for l in fh:
        if '"fin"' not in l:
            continue
        d = json.loads(l)
        if d.get('st') in ('accepted', 'completed') and 'fin' in d:
            sid.append(int(d['s'])); fls.append(d.get('fl', []))
assert len(sid) == len(sh['ok'])
idx = np.flatnonzero(sh['ok'])
log.write('rows %d accepted %d (%.0fs)\n' % (len(sid), len(idx), time.time() - t0)); log.flush()
# growth tables
sc = G.sampling_circuit()
nq = G.nq_local; nS = G.R0 * G.C0
L_inst, L_q1, L_q2, L_p, L_nc = GF['L_inst'], GF['L_q1'], GF['L_q2'], GF['L_p'], GF['L_nc']
c_loc, c_p1, c_p2 = GF['c_loc'], GF['c_p1'], GF['c_p2']
cstart = np.concatenate([[0], np.cumsum(L_nc)[:-1]]).astype(np.int64)
NOISE = ('DEPOLARIZE1', 'DEPOLARIZE2', 'X_ERROR', 'Z_ERROR')
inst_rng = {}
for l0 in range(len(L_inst)):
    j = int(L_inst[l0])
    inst_rng.setdefault(j, [l0, l0 + 1])[1] = l0 + 1
assert sum(1 for i in sc if i.name in NOISE) == len(inst_rng)


def grow(FX, FZ, forced, rng):
    m = FX.shape[0]; B = 4096
    sim = stim.FlipSimulator(batch_size=B, disable_stabilizer_randomization=True, num_qubits=nq,
                             seed=int(rng.integers(1 << 30)))
    sim.do(G.prep)
    mx = np.zeros((nS, B), np.bool_); mz = np.zeros((nS, B), np.bool_)
    mx[:, :m] = FX.T.astype(bool); mz[:, :m] = FZ.T.astype(bool)
    if mx.any():
        sim.broadcast_pauli_errors(pauli='X', mask=mx)
    if mz.any():
        sim.broadcast_pauli_errors(pauli='Z', mask=mz)
    fb = defaultdict(list)
    for col, comps in enumerate(forced):
        for c in comps:
            fb[int(L_inst[c_loc[c]])].append((col, int(c_loc[c]), int(c)))
    fired = [[] for _ in range(m)]
    for j, inst in enumerate(sc):
        if j not in inst_rng:
            sim.do(inst)
            continue
        l0, l1 = inst_rng[j]
        U = rng.random((l1 - l0, m)) < L_p[l0:l1, None]
        li, col = np.nonzero(U)
        l = li + l0
        comp = cstart[l] + rng.integers(0, L_nc[l])
        if j in fb:
            ff = fb[j]
            fset = {(c_, l_) for c_, l_, _ in ff}
            keep = np.array([(int(c_), int(l_)) not in fset for c_, l_ in zip(col, l)], bool) if len(l) else np.zeros(0, bool)
            col = np.concatenate([col[keep], [x[0] for x in ff]]).astype(np.int64)
            l = np.concatenate([l[keep], [x[1] for x in ff]]).astype(np.int64)
            comp = np.concatenate([comp[keep], [x[2] for x in ff]]).astype(np.int64)
        if len(l) == 0:
            continue
        mXm = np.zeros((nq, B), np.bool_); mZm = np.zeros((nq, B), np.bool_)
        for qa, pa in ((L_q1[l], c_p1[comp]), (L_q2[l], c_p2[comp])):
            ok = qa >= 0
            xs = ok & ((pa == 1) | (pa == 2)); zs = ok & ((pa == 2) | (pa == 3))
            mXm[qa[xs], col[xs]] = True; mZm[qa[zs], col[zs]] = True
        sim.broadcast_pauli_errors(pauli='X', mask=mXm)
        sim.broadcast_pauli_errors(pauli='Z', mask=mZm)
        for c_, cc in zip(col, comp):
            fired[int(c_)].append(int(cc))
    det = sim.get_detector_flips()[:, :m].T.astype(np.uint8)
    obs = sim.get_observable_flips()[:, :m].T.astype(np.uint8)
    return det, obs, fired


def handover(Dp, I):
    mm = A.m['X']
    msyn = mm.syndromes(Dp)
    if mm.flag_cols:
        msyn[:, mm.flag_cols] = 0
    gsyn = I[:, IMX.sel].copy(); iv = gsyn[:, IMX.g_cols].copy()
    msyn[:, IMX.final_cols] = iv; gsyn[:, IMX.g_cols] = 0
    return IMX.infer(msyn, gsyn)


out = defaultdict(list)
for b0 in range(0, len(idx), 4096):
    rb = idx[b0:b0 + 4096]
    rngb = np.random.default_rng([seed, 7, b0])
    forced = [gp['g'][sid[r]] for r in rb]
    det, obs, fired = grow(sh['fx'][rb], sh['fz'][rb], forced, rngb)
    Dp = sh['D'][rb]
    mZl, mXl = oi.m_last(Dp, sh['fx'][rb], sh['fz'][rb])
    I = sample.apply_refs(G, det, mZl, mXl)
    pX, gX, xi = XSW.decode(Dp, I, handover(Dp, I), exs=[[] for _ in range(len(rb))])
    aX = (obs[:, 0] ^ pX).astype(np.uint8)
    bad = 1 - fidelity(sh['psi'][rb], aX, np.zeros(len(rb), np.uint8))
    N = np.array([[J.count(fls[r], fired[i])[k] for k in (4, 5)] for i, r in enumerate(rb)])
    den = sum(beta[k] * N[:, (4, 5).index(k)] / J.R[k] for k in beta)
    assert (den > 0).all(), 'a forced shot without its core'
    for k_, v_ in (('s', np.array([sid[r] for r in rb])), ('w', 1.0 / den), ('gX', gX), ('aX', aX), ('bad', bad), ('N', N)):
        out[k_].append(np.asarray(v_))
    log.write('block %d: %d shots, %d X failures (%.0fs)\n' % (b0 // 4096, len(rb), int((bad > 1e-6).sum()), time.time() - t0))
    log.flush()
res = {k: np.concatenate(v) for k, v in out.items()} if out else {}
np.savez_compressed(pre + '.gj%d.npz' % D_, n_total=n, beta=json.dumps(beta), R=np.array([J.R[4], J.R[5]]), **res)
for ext in ('.jsonl', '.force'):
    if os.path.exists(pre + ext):
        os.remove(pre + ext)
log.write('done %.0fs\n' % (time.time() - t0)); log.close()
print('done', pre)
