# Growth regrowth with explicit faults, natural or with forced growth chain cores (agent R8G_growth).
# Pass rows: the catalyst-accepted rows of natural chunks (g8 output <prefix>.g<D>.npz: packed pass detectors, final
# frame, output state; <prefix>.w.npz: pass core counts), or --clean N rows of a fault-free pass.  Each row is regrown
# <reps> times.  Every growth location of the stim sampling circuit is drawn explicitly (DEPOLARIZE1/2, X_ERROR,
# Z_ERROR at their own rates, outcome uniform), the faults are injected by stepping a FlipSimulator through the circuit
# (frame of the pass injected first, as g8), and the X sector is decoded by the production joint X decoder (XSW,
# hand-over inference as g8).  Forced mode: each shot holds one core of family Gk (gfam.py) drawn with probability
# beta_k, R(S)/R_k, components at distinct locations; the importance weight is w = 1 / sum_k beta_k N_k(x) / R_k with
# N_k(x) the number of Gk cores among all fired components (natural and forced).  Natural mode: w = 1, N_k recorded.
# Output per shot: pass row, rep, family drawn, N3, N4, N5, w, gX, X residual aX, 1 - F with the Z residual zero.
#   python3 gforce.py <design rx> <noise> <p> <q> <pirdir> <D> <gfam.npz> <forced:G3=a,G4=b,G5=c | natural> <reps>
#                     <seed> <out.npz> [--clean N] [--maxrows M] <chunk prefix> [...]
import sys, os, json, time, argparse, itertools
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r9paths as RP
ap = argparse.ArgumentParser()
for x in ('design', 'noise', 'p', 'q', 'pirdir', 'D', 'gfam', 'mode', 'reps', 'seed', 'out'):
    ap.add_argument(x)
ap.add_argument('prefixes', nargs='*')
ap.add_argument('--clean', type=int, default=0)
ap.add_argument('--maxrows', type=int, default=0)
ap.add_argument('--block', type=int, default=4096)
a = ap.parse_intermixed_args()
os.environ['R2M_PIRDIR'] = a.pirdir
sys.path.insert(0, RP.R2MA)
import g3m  # noqa: E402
work = os.path.join(RP.WORK, 'gforce_%d' % os.getpid())
os.makedirs(work, exist_ok=True)
g3m.setup_work(work)
import common as C
import growth, interface, passdec, zsplit_t, g3run, sample
import stim
from post.decoders import fidelity
t0 = time.time()
D_ = int(a.D); reps = int(a.reps); seed = int(a.seed)
GF = np.load(a.gfam)
pg = float(GF['p'])
pir = C.pir_path(a.design, a.noise, a.p)
oi = C.OuterInfo(pir)
G = growth.Growth(oi.R, oi.C, D_, 5, a.noise, pg)
A = passdec.make_analyzer(pir, float(a.q))
IMX = interface.InterfaceMatcher('X', A.m['X'], G, oi)
circ, sel = G.standalone_circuit('X')
mgx, selx = g3run._gapm(circ), np.array(sel, dtype=np.int64)
XSW = zsplit_t.ZSplitT(A, IMX, mgx, selx, oi, A.m['X'].ilp, None, soft=False, sector='X')
sc = G.sampling_circuit()
nq = G.nq_local; nS = G.R0 * G.C0
print('models %.0fs' % (time.time() - t0), flush=True)
# family tables
L_inst, L_q1, L_q2, L_p, L_nc = GF['L_inst'], GF['L_q1'], GF['L_q2'], GF['L_p'], GF['L_nc']
c_loc, c_p1, c_p2, c_pr, c_edge = GF['c_loc'], GF['c_p1'], GF['c_p2'], GF['c_pr'], GF['c_edge']
cstart = np.concatenate([[0], np.cumsum(L_nc)[:-1]]).astype(np.int64)
NOISE = ('DEPOLARIZE1', 'DEPOLARIZE2', 'X_ERROR', 'Z_ERROR')
inst_rng = {}
for l0 in range(len(L_inst)):
    j = int(L_inst[l0])
    if j not in inst_rng:
        inst_rng[j] = [l0, l0 + 1]
    else:
        inst_rng[j][1] = l0 + 1
assert all(sc[j].name in NOISE for j in inst_rng) and sum(1 for i in sc if i.name in NOISE) == len(inst_rng)
for j, (l0, l1) in inst_rng.items():          # one fault per qubit per noise instruction (masks are set, not toggled)
    qs = np.concatenate([L_q1[l0:l1], L_q2[l0:l1][L_q2[l0:l1] >= 0]])
    assert len(np.unique(qs)) == len(qs), j
KS = (3, 4, 5)
cores = {k: GF['cores%d' % k] for k in KS}
Rk = {k: GF['R%d' % k] for k in KS}
Rtot = {k: float(Rk[k].sum()) for k in KS}
cidx = {k: {tuple(int(x) for x in S): i for i, S in enumerate(cores[k])} for k in KS}
chain_edge = np.zeros(len(GF['E_u']), bool)
chain_edge[np.unique(GF['chains'])] = True
ecomps = defaultdict(list)
for cid in np.flatnonzero(c_edge >= 0):
    ecomps[int(c_edge[cid])].append(int(cid))
ecomps = {e: (np.array(v), np.cumsum(c_pr[v]) / c_pr[v].sum()) for e, v in ecomps.items()}
natural = (a.mode == 'natural')
beta = {}
if not natural:
    for kv in a.mode.split(','):
        k, v = kv.split('=')
        beta[int(k[1:])] = float(v)
    s = sum(beta.values()); beta = {k: v / s for k, v in beta.items()}
cumR = {k: np.cumsum(Rk[k]) / Rtot[k] for k in KS}
print('family: R3 %.3e R4 %.3e R5 %.3e per growth shot; mode %s %s' % (Rtot[3], Rtot[4], Rtot[5], a.mode, beta), flush=True)
# pass rows
rows = []
if a.clean:
    nd = A.ndet
    Dp = np.zeros((a.clean, nd), np.uint8); fx = np.zeros((a.clean, nS), np.uint8); fz = np.zeros((a.clean, nS), np.uint8)
    from post.decoders import OMEGA2           # the target state itself (fidelity's reference)
    psi = np.tile(np.asarray(OMEGA2, complex).reshape(1, 2) / np.linalg.norm(OMEGA2), (a.clean, 1))
    rows.append(dict(D=Dp, fx=fx, fz=fz, psi=psi, chunk=-1, row=np.arange(a.clean), cls=np.array(['none'] * a.clean)))
from e2e_lowp import cls_of
for ci, pre in enumerate(a.prefixes):
    g = np.load('%s.g%d.npz' % (pre, D_))
    w = np.load(pre + '.w.npz')
    assert np.array_equal(g['s'], w['s'])
    cl = np.array([cls_of(w, j) for j in range(len(w['s']))])
    ndt = int(g['ndet'])
    Dp = np.unpackbits(g['Dp'], axis=1)[:, :ndt]
    rows.append(dict(D=Dp, fx=np.unpackbits(g['fx'], axis=1)[:, :nS], fz=np.unpackbits(g['fz'], axis=1)[:, :nS],
                     psi=g['psi'], chunk=ci, row=np.arange(len(cl)), cls=cl))
RD = np.concatenate([r['D'] for r in rows]); RFX = np.concatenate([r['fx'] for r in rows])
RFZ = np.concatenate([r['fz'] for r in rows]); RPSI = np.concatenate([r['psi'] for r in rows])
RCH = np.concatenate([np.full(len(r['row']), r['chunk']) for r in rows]); RROW = np.concatenate([r['row'] for r in rows])
RCL = np.concatenate([r['cls'] for r in rows])
use = np.flatnonzero(RCL == 'none')
if a.maxrows:
    use = use[:a.maxrows]
print('%d pass rows, %d of class none used, %d reps (%.0fs)' % (len(RCL), len(use), reps, time.time() - t0), flush=True)
rng = np.random.default_rng(seed)
jobs = np.repeat(use, reps)
rep_of = np.tile(np.arange(reps), len(use))


def draw_core(k):
    i = int(np.searchsorted(cumR[k], rng.random() * cumR[k][-1], side='right'))
    i = min(i, len(cumR[k]) - 1)
    S = cores[k][i]
    while True:
        comps = []
        for e in S:
            v, cp = ecomps[int(e)]
            comps.append(int(v[min(int(np.searchsorted(cp, rng.random() * cp[-1], side='right')), len(v) - 1)]))
        locs = [int(c_loc[c]) for c in comps]
        if len(set(locs)) == len(locs):
            return comps


def grow(cols_rows, forced):
    n = len(cols_rows)
    B = a.block
    sim = stim.FlipSimulator(batch_size=B, disable_stabilizer_randomization=True, num_qubits=nq,
                             seed=int(rng.integers(1 << 30)))
    sim.do(G.prep)
    mx = np.zeros((nS, B), np.bool_); mz = np.zeros((nS, B), np.bool_)
    mx[:, :n] = RFX[cols_rows].T.astype(bool); mz[:, :n] = RFZ[cols_rows].T.astype(bool)
    if mx.any():
        sim.broadcast_pauli_errors(pauli='X', mask=mx)
    if mz.any():
        sim.broadcast_pauli_errors(pauli='Z', mask=mz)
    fb = defaultdict(list)                   # forced by instruction: (col, loc, comp)
    for col, comps in enumerate(forced):
        for c in comps:
            fb[int(L_inst[c_loc[c]])].append((col, int(c_loc[c]), c))
    fired_edges = [[] for _ in range(n)]
    nfired = np.zeros(n, np.int32)
    for j, inst in enumerate(sc):
        if j not in inst_rng:
            sim.do(inst)
            continue
        l0, l1 = inst_rng[j]
        U = rng.random((l1 - l0, n)) < L_p[l0:l1, None]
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
        mX = np.zeros((nq, B), np.bool_); mZ = np.zeros((nq, B), np.bool_)
        for qa, pa in ((L_q1[l], c_p1[comp]), (L_q2[l], c_p2[comp])):
            ok = qa >= 0
            xs = ok & ((pa == 1) | (pa == 2)); zs = ok & ((pa == 2) | (pa == 3))
            mX[qa[xs], col[xs]] = True; mZ[qa[zs], col[zs]] = True
        sim.broadcast_pauli_errors(pauli='X', mask=mX)
        sim.broadcast_pauli_errors(pauli='Z', mask=mZ)
        np.add.at(nfired, col, 1)
        e = c_edge[comp]
        m = (e >= 0)
        if m.any():
            m[m] = chain_edge[e[m]]
        for c_, e_ in zip(col[m], e[m]):
            fired_edges[int(c_)].append(int(e_))
    det = sim.get_detector_flips()[:, :n].T.astype(np.uint8)
    obs = sim.get_observable_flips()[:, :n].T.astype(np.uint8)
    N = np.zeros((n, 3), np.int64)
    for c_ in range(n):
        fe = fired_edges[c_]
        if len(fe) < 3:
            continue
        cnt = defaultdict(int)
        for e_ in fe:
            cnt[e_] += 1
        E = sorted(cnt)
        for ki, k in enumerate(KS):
            if len(E) < k:
                continue
            for S in itertools.combinations(E, k):
                if S in cidx[k]:
                    N[c_, ki] += int(np.prod([cnt[x] for x in S]))
    return det, obs, N, nfired


def handover(D, I):
    m = A.m['X']
    msyn = m.syndromes(D)
    if m.flag_cols:
        msyn[:, m.flag_cols] = 0
    gsyn = I[:, IMX.sel].copy(); iv = gsyn[:, IMX.g_cols].copy()
    msyn[:, IMX.final_cols] = iv; gsyn[:, IMX.g_cols] = 0
    return IMX.infer(msyn, gsyn)


out = defaultdict(list)
B = a.block
ck = a.out + '.ckpt'
os.makedirs(ck, exist_ok=True)
for b0 in range(0, len(jobs), B):
    t1 = time.time()
    cf = os.path.join(ck, 'b%d.npz' % (b0 // B))
    if os.path.exists(cf):
        z = np.load(cf)
        for k_ in z.files:
            out[k_].append(z[k_])
        continue
    rng = np.random.default_rng([seed, b0 // B])
    cr = jobs[b0:b0 + B]
    n = len(cr)
    fam = np.zeros(n, np.int8)
    forced = [[] for _ in range(n)]
    if not natural:
        ks = list(beta)
        pk = np.array([beta[k] for k in ks])
        fam = np.array(ks)[rng.choice(len(ks), size=n, p=pk)].astype(np.int8)
        forced = [draw_core(int(k)) for k in fam]
    det, obs, N, nf = grow(cr, forced)
    Dp = RD[cr]
    mZl, mXl = oi.m_last(Dp, RFX[cr], RFZ[cr])
    I = sample.apply_refs(G, det, mZl, mXl)
    uX = handover(Dp, I)
    pX, gX, xi = XSW.decode(Dp, I, uX, exs=[[] for _ in range(n)])
    aX = (obs[:, 0] ^ pX).astype(np.uint8)
    F0 = fidelity(RPSI[cr], aX, np.zeros(n, np.uint8))
    if natural:
        w = np.ones(n)
    else:
        den = sum(beta[k] * N[:, KS.index(k)] / Rtot[k] for k in beta)
        assert (den > 0).all()
        w = 1.0 / den
    blk = {}
    for k_, v_ in (('row', cr), ('chunk', RCH[cr]), ('prow', RROW[cr]), ('rep', rep_of[b0:b0 + n]), ('fam', fam),
                   ('N', N), ('w', w), ('gX', gX), ('aX', aX), ('bad', 1 - F0), ('nfired', nf),
                   ('ov', xi['overflow'])):
        blk[k_] = np.asarray(v_)
        out[k_].append(blk[k_])
    np.savez(cf + '.tmp.npz', **blk)
    os.replace(cf + '.tmp.npz', cf)
    nb = int((1 - F0 > 1e-6).sum())
    print('block %d: %d shots, %d X failures, N3>=1 %d, %.0fs' % (b0 // B, n, nb, int((N[:, 0] > 0).sum()),
          time.time() - t1), flush=True)
res = {k: np.concatenate(v) for k, v in out.items()}
res.update(mode=a.mode, beta=json.dumps(beta), R=np.array([Rtot[k] for k in KS]), reps=reps, D=D_, p=pg,
           prefixes=json.dumps(a.prefixes), clean=a.clean)
np.savez_compressed(a.out, **res)
for f in os.listdir(ck):
    os.remove(os.path.join(ck, f))
os.rmdir(ck)
print('done %d shots %.0fs' % (len(jobs), time.time() - t0))
