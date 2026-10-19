# Growth chain-core families G3, G4, G5 for the X sector of the growth stage (agent R8G_growth).
# Every physical fault component of the growth circuit (stim sampling circuit of growth.Growth: each location of
# DEPOLARIZE1 / DEPOLARIZE2 / X_ERROR / Z_ERROR and each of its 3 / 15 / 1 / 1 Pauli outcomes) is simulated alone
# (stim FlipSimulator, noise off, the fault injected where it occurs) to get its X-sector effect: the X-sector growth
# detectors it flips and whether it flips obs 0 (Zbar).  Components with the same graphlike effect (1 or 2 X-sector
# detectors) form one edge.  The minimal-hop X logicals of this graph (odd-parity cycles through the boundary node,
# found by BFS in the parity-doubled graph) are the growth's hand-over chains (7 hops: the S width).  Family Gk is
# the set of distinct k-edge subsets of those chains.  Core weight R(S) = sum over component choices (one component
# per edge, distinct locations) of the product of component probabilities, exact by inclusion-exclusion over set
# partitions; R_k = sum_S R(S) per growth shot.  With forced sampling (core drawn with probability R(S)/R_k, its
# components drawn proportional to their probabilities at distinct locations, every other location natural)
# q_k(x)/p(x) = N_k(x)/R_k, N_k(x) = sum_S prod_{e in S} n_e(x), n_e = fired components with effect e (gforce.py).
#   python3 gfam.py <design rx> <noise> <p> <pirdir> <D> <out.npz> [<p of the pass PIR, for R0 x C0 only>]
import sys, os, time, itertools
from collections import defaultdict, deque
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r9paths as RP
dx, noise, p, pirdir, D_, outp = sys.argv[1:7]
D_ = int(D_)
os.environ['R2M_PIRDIR'] = pirdir
sys.path.insert(0, RP.R2MA)
import g3m  # noqa: E402
work = os.path.join(RP.WORK, 'gfam_%d' % os.getpid())
os.makedirs(work, exist_ok=True)
g3m.setup_work(work)
import common as C
import growth
import stim
t0 = time.time()
pir = C.pir_path(dx, noise, sys.argv[7] if len(sys.argv) > 7 else p)
oi = C.OuterInfo(pir)
G = growth.Growth(oi.R, oi.C, D_, 5, noise, float(p))
sc = G.sampling_circuit()
nq = G.nq_local
NOISE = {'DEPOLARIZE1': 3, 'DEPOLARIZE2': 15, 'X_ERROR': 1, 'Z_ERROR': 1}
# locations: inst index, q1, q2 (-1), probability, number of components; components: loc, pauli on q1, pauli on q2
# pauli codes 0 I, 1 X, 2 Y, 3 Z (DEPOLARIZE2 order: all (a, b) != (0, 0), a major)
L_inst, L_q1, L_q2, L_p, L_nc = [], [], [], [], []
for j, inst in enumerate(sc):
    nm = inst.name
    if nm not in NOISE:
        continue
    pr = inst.gate_args_copy()[0]
    t = [x.value for x in inst.targets_copy()]
    if nm == 'DEPOLARIZE2':
        for a in range(0, len(t), 2):
            L_inst.append(j); L_q1.append(t[a]); L_q2.append(t[a + 1]); L_p.append(pr); L_nc.append(15)
    else:
        for a in t:
            L_inst.append(j); L_q1.append(a); L_q2.append(-1); L_p.append(pr); L_nc.append(NOISE[nm])
L_inst = np.array(L_inst, np.int32); L_q1 = np.array(L_q1, np.int32); L_q2 = np.array(L_q2, np.int32)
L_p = np.array(L_p); L_nc = np.array(L_nc, np.int32)
L_kind = np.array([sc[int(j)].name for j in L_inst])
c_loc, c_p1, c_p2 = [], [], []
for l in range(len(L_inst)):
    nm = L_kind[l]
    if nm == 'DEPOLARIZE2':
        for a in range(4):
            for b in range(4):
                if a or b:
                    c_loc.append(l); c_p1.append(a); c_p2.append(b)
    elif nm == 'DEPOLARIZE1':
        for a in (1, 2, 3):
            c_loc.append(l); c_p1.append(a); c_p2.append(0)
    elif nm == 'X_ERROR':
        c_loc.append(l); c_p1.append(1); c_p2.append(0)
    else:
        c_loc.append(l); c_p1.append(3); c_p2.append(0)
c_loc = np.array(c_loc, np.int32); c_p1 = np.array(c_p1, np.int8); c_p2 = np.array(c_p2, np.int8)
c_pr = L_p[c_loc] / L_nc[c_loc]
NC = len(c_loc)
print('D=%d: %d locations, %d components, total prob %.3f (%.0fs)' % (D_, len(L_inst), NC, L_p.sum(), time.time() - t0),
      flush=True)
isX = (G.det_sector == 'X')
xidx = np.flatnonzero(isX)
nX = len(xidx)
# single-fault effects
B = 8192
effX = [None] * NC
nZeff = np.zeros(NC, np.int32)
for b0 in range(0, NC, B):
    cols = np.arange(b0, min(NC, b0 + B))
    n = len(cols)
    sim = stim.FlipSimulator(batch_size=B, disable_stabilizer_randomization=True, num_qubits=nq, seed=1)
    sim.do(G.prep)
    by_inst = defaultdict(list)
    for kk, cid in enumerate(cols):
        by_inst[int(L_inst[c_loc[cid]])].append(kk)
    for j, inst in enumerate(sc):
        if inst.name in NOISE:
            kk = by_inst.get(j)
            if kk:
                kk = np.array(kk)
                cid = cols[kk]
                mX = np.zeros((nq, B), np.bool_); mZ = np.zeros((nq, B), np.bool_)
                for qa, pa in ((L_q1[c_loc[cid]], c_p1[cid]), (L_q2[c_loc[cid]], c_p2[cid])):
                    ok = qa >= 0
                    xs = ok & ((pa == 1) | (pa == 2)); zs = ok & ((pa == 2) | (pa == 3))
                    mX[qa[xs], kk[xs]] = True; mZ[qa[zs], kk[zs]] = True
                if mX.any():
                    sim.broadcast_pauli_errors(pauli='X', mask=mX)
                if mZ.any():
                    sim.broadcast_pauli_errors(pauli='Z', mask=mZ)
            continue
        sim.do(inst)
    det = sim.get_detector_flips()[:, :n]
    obs = sim.get_observable_flips()[:, :n]
    dX = np.ascontiguousarray(det[xidx].T)
    nZeff[cols] = det[~isX].sum(axis=0)
    for kk in range(n):
        d = np.flatnonzero(dX[kk])
        effX[cols[kk]] = (tuple(int(x) for x in d), int(obs[0, kk]))
print('effects done (%.0fs)' % (time.time() - t0), flush=True)
# edges: graphlike X effects
eid_of = {}
E_u, E_v, E_par = [], [], []
c_edge = np.full(NC, -1, np.int32)
nhyper = 0; phyper = 0.0; nlog = 0
for cid in range(NC):
    d, o = effX[cid]
    if len(d) == 0:
        if o:
            nlog += 1
        continue
    if len(d) > 2:
        nhyper += 1; phyper += c_pr[cid]
        continue
    key = (d, o)
    if key not in eid_of:
        eid_of[key] = len(E_u)
        E_u.append(d[0]); E_v.append(d[1] if len(d) == 2 else nX); E_par.append(o)
    c_edge[cid] = eid_of[key]
NE = len(E_u)
E_u = np.array(E_u, np.int32); E_v = np.array(E_v, np.int32); E_par = np.array(E_par, np.int8)
E_pi = np.bincount(c_edge[c_edge >= 0], weights=c_pr[c_edge >= 0], minlength=NE)
print('%d edges (prob %.3f), %d hyper components (prob %.4f), %d undetectable logical components' % (
    NE, E_pi.sum(), nhyper, phyper, nlog), flush=True)
assert nlog == 0
# parity-doubled BFS from (boundary, 0)
NB = nX
adj = defaultdict(list)
for e in range(NE):
    adj[int(E_u[e])].append((int(E_v[e]), e)); adj[int(E_v[e])].append((int(E_u[e]), e))
INF = 1 << 30
dist = np.full((nX + 1, 2), INF, np.int64)
dist[NB, 0] = 0
dq = deque([(NB, 0)])
while dq:
    u, pu = dq.popleft()
    for v, e in adj[u]:
        pv = pu ^ int(E_par[e])
        if dist[v, pv] == INF:
            dist[v, pv] = dist[u, pu] + 1
            dq.append((v, pv))
Lmin = int(dist[NB, 1])
print('minimal X logical: %d hops' % Lmin, flush=True)
# all shortest walks (B,0) -> (B,1): forward edges keep dist0 + 1 and stay on a shortest walk (dist0 + dist1 = L,
# dist1(x, p) = dist0(x, 1 - p) by symmetry)
on = lambda v, pv: dist[v, pv] + dist[v, 1 - pv] == Lmin
cnt = {}


def count(u, pu):
    if (u, pu) == (NB, 1):
        return 1
    k = (u, pu)
    if k in cnt:
        return cnt[k]
    s = 0
    for v, e in adj[u]:
        pv = pu ^ int(E_par[e])
        if dist[v, pv] == dist[u, pu] + 1 and on(v, pv):
            s += count(v, pv)
    cnt[k] = s
    return s


sys.setrecursionlimit(10000)
nch = count(NB, 0)
print('%d minimal chains' % nch, flush=True)
assert nch <= 3000000, nch
chains = []


def walk(u, pu, path):
    if (u, pu) == (NB, 1):
        chains.append(tuple(path))
        return
    for v, e in adj[u]:
        pv = pu ^ int(E_par[e])
        if dist[v, pv] == dist[u, pu] + 1 and on(v, pv):
            path.append(e); walk(v, pv, path); path.pop()


walk(NB, 0, [])
chains = np.array(sorted(set(tuple(sorted(c)) for c in chains)), np.int32)
print('%d distinct chain edge sets (%.0fs)' % (len(chains), time.time() - t0), flush=True)
# per edge: location -> probability of its components at that location
a_e = [defaultdict(float) for _ in range(NE)]
for cid in np.flatnonzero(c_edge >= 0):
    a_e[c_edge[cid]][int(c_loc[cid])] += c_pr[cid]
locs_e = [set(d) for d in a_e]


def set_partitions(items):
    if not items:
        yield []
        return
    first, rest = items[0], items[1:]
    for part in set_partitions(rest):
        for i in range(len(part)):
            yield part[:i] + [[first] + part[i]] + part[i + 1:]
        yield [[first]] + part


FACT = [1, 1, 2, 6, 24, 120]


def R_exact(S):
    S = list(S)
    shared = any(locs_e[a] & locs_e[b] for a, b in itertools.combinations(S, 2))
    if not shared:
        return float(np.prod(E_pi[S])), False
    tot = 0.0
    for part in set_partitions(S):
        term = 1.0
        for blk in part:
            if len(blk) == 1:
                term *= E_pi[blk[0]]
            else:
                common = set.intersection(*[locs_e[x] for x in blk])
                sb = sum(np.prod([a_e[x][l] for x in blk]) for l in common)
                term *= ((-1) ** (len(blk) - 1)) * FACT[len(blk) - 1] * sb
            if term == 0.0:
                break
        tot += term
    return tot, True


out = dict(design=dx, noise=noise, p=float(p), D=D_, Lmin=Lmin, nX=nX, xidx=xidx.astype(np.int32),
           L_inst=L_inst, L_q1=L_q1, L_q2=L_q2, L_p=L_p, L_nc=L_nc, c_loc=c_loc, c_p1=c_p1, c_p2=c_p2, c_pr=c_pr,
           c_edge=c_edge, E_u=E_u, E_v=E_v, E_par=E_par, E_pi=E_pi, chains=chains)
for k in (3, 4, 5):
    cores = set()
    for ch in chains:
        for S in itertools.combinations(ch, k):
            cores.add(S)
    cores = np.array(sorted(cores), np.int32)
    R = np.zeros(len(cores)); nsh = 0
    for i, S in enumerate(cores):
        R[i], sh = R_exact(S)
        nsh += sh
    assert (R > 0).all()
    out['cores%d' % k] = cores; out['R%d' % k] = R
    print('G%d: %d cores (%d with shared locations), R = %.3e per growth shot (%.0fs)' % (k, len(cores), nsh, R.sum(),
          time.time() - t0), flush=True)
np.savez_compressed(outp, **out)
print('saved', outp)
