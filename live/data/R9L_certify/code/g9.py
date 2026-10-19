# g9.py (agent R9L_certify): R8G's g8.py growth restricted to a selected subset of catalyst-accepted rows, namely the
# rows whose production pass est (dec_is, in <w.npz>) is at or below --emax.  Forced chunks are mostly rejected by the
# catalyst rule, and only rows inside the scoreboard est cut can enter the end-to-end result, so only those are grown.
# The selected engine records are first copied into a small plain jsonl (<tag>.sel<emax>.jsonl); the growth, decoders
# and outputs are those of g8.py (stim seeds gseed = seed*7+1+1000*D, blocks of 4096).
#   python g9.py <design rx> <noise> <p> <q> <pirdir> <tag> <D> <f1.json> <out.npz> --w <w.npz> --emax 1e-8
# Original g8.py header follows.
# Growth stage of the deep set-3b designs for any chunk of pass shots, natural or forced (agent R8G_growth).
# A copy of R2M's g3m.py growth (production X split decoder XSW, Z joint matching WpZ, A's ZT split decoder WtZ with
# the t60t catalyst transients; ZM = per-class min of WpZ and WtZ is formed in the analysis) with three changes:
#   * the growth target D is a parameter (11 or 15; R7D's 11x11 growth matches GSJ's d = 15 grafted code),
#   * the transient table of ZT is frozen (fitted once on a natural chunk, R7F's f1.json), so forced chunks see the
#     same decoder as natural ones (g3m refits it on every chunk),
#   * the growth is simulated in blocks of 4096 shots with g3m's stim seeds (seed*7+1, batch k -> *1000003 + k), so on
#     the same platform a natural chunk gets the same growth samples as g3m, and every block is checkpointed.
# Per catalyst-accepted shot (production policy tl2s, as t60t and g3m) it stores the engine shot id, the decoder
# outputs, the exact fidelities, and the packed detector rows (pass D and joint growth I) for later re-decoding.
#   python g8.py <design rx> <noise> <p> <q> <pirdir> <tag> <D> <f1.json> <out.npz> [--gseed S] [--limit N]
import sys, os, json, time, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r9paths as RP
ap = argparse.ArgumentParser()
for a in ('design', 'noise', 'p', 'q', 'pirdir', 'tag', 'D', 'f1', 'out'):
    ap.add_argument(a)
ap.add_argument('--gseed', type=int, default=None)
ap.add_argument('--limit', type=int, default=0)
ap.add_argument('--block', type=int, default=4096)
ap.add_argument('--zero', action='store_true', help='growth sampled without noise (tests)')
ap.add_argument('--w', required=True, help='isw.py output of the chunk (accepted rows: s, est)')
ap.add_argument('--emax', type=float, default=1e-8)
a = ap.parse_args()
os.environ['R2M_PIRDIR'] = a.pirdir
sys.path.insert(0, RP.R2MA)
import g3m  # noqa: E402  (rx design table, pir paths)
work = os.path.join(RP.WORK, 'g8_%d' % os.getpid())
os.makedirs(work, exist_ok=True)
g3m.setup_work(work)
import common as C
import growth, interface, joint, passdec, zsplit_t, g3run
import stim
from post.mirror import make_gap_matching
from post.liftgap import LiftGap2
from post.liftgap_t import TransientExtras
from post.decoders import fidelity
D_ = int(a.D); q = float(a.q)
t0 = time.time()
pir = C.pir_path(a.design, a.noise, a.p)


class Models:
    def __init__(self):
        self.oi = C.OuterInfo(pir)
        R0, C0 = self.oi.R, self.oi.C
        self.G = growth.Growth(R0, C0, D_, 5, a.noise, float(a.p))
        self.Gs = growth.Growth(R0, C0, D_, 5, a.noise, float(a.p), zero_noise=True) if a.zero else self.G
        self.A = passdec.make_analyzer(pir, q)
        self.IM = {s: interface.InterfaceMatcher(s, self.A.m[s], self.G, self.oi) for s in 'XZ'}
        self.GD = {}
        for s in 'XZ':
            circ, sel = self.G.standalone_circuit(s)
            self.GD[s] = (g3run._gapm(circ), np.array(sel, dtype=np.int64))
        self.JZ = joint.JointModel(pir, self.G, q, oi=self.oi, growth=True, sectors='Z')
        nb = make_gap_matching(self.JZ.m['Z'], self.JZ.m['Z'].flag_cols)
        assert nb == 0, nb
        mZ = self.A.m['Z']
        self.lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
        mg, sel = self.GD['Z']
        self.ZS = zsplit_t.ZSplitT(self.A, self.IM['Z'], mg, sel, self.oi, self.lgZ, None, soft=False)
        mgx, selx = self.GD['X']
        self.XSW = zsplit_t.ZSplitT(self.A, self.IM['X'], mgx, selx, self.oi, self.A.m['X'].ilp, None, soft=False,
                                    sector='X')
        self.TE = TransientExtras(pir, self.lgZ, mZ, q, kappa=0.2, scale=1.0)
        d = json.load(open(a.f1))
        enc = lambda k: json.dumps([k[0], k[1]], default=lambda o: list(o))  # noqa: E731  (dec_is.py encoding)
        keys = {enc(ks): ks for dd, ks in self.TE.det_ks.items()}
        self.TE.f1 = {keys[k]: v for k, v in d['f1'].items() if k in keys}
        self.TE.n_fit = d['n']
        self.nf1 = (len(self.TE.f1), len(d['f1']))
        self.ZS.TE = self.TE


M = Models()
G, A = M.G, M.A
print('models %.0fs (D=%d, f1 entries %d of %d)' % (time.time() - t0, D_, M.nf1[0], M.nf1[1]), flush=True)
# shots: the catalyst-accepted rows of the chunk, in record order (g3m.lean_load = SoftAnalyzer.load rows and ok)
wz = np.load(a.w)
want = set(int(x) for x in wz['s'][wz['est'] <= a.emax])
sel = '%s.sel%.0e.jsonl' % (a.out[:-4] if a.out.endswith('.npz') else a.out, a.emax)   # in our own folder
if not os.path.exists(sel):
    import gzip
    src_j = a.tag + '.jsonl' if os.path.exists(a.tag + '.jsonl') else a.tag + '.jsonl.gz'
    op = gzip.open if src_j.endswith('.gz') else open
    nsel = 0
    with op(src_j, 'rt') as fi, open(sel + '.tmp', 'w') as fo:
        for l in fi:
            if '"fin"' not in l:
                continue
            d = json.loads(l)
            if d.get('st') in ('accepted', 'completed') and 'fin' in d and int(d['s']) in want:
                fo.write(l if l.endswith('\n') else l + '\n'); nsel += 1
    os.replace(sel + '.tmp', sel)
jl = sel
sid = []
with open(jl) as fh:
    for l in fh:
        d = json.loads(l)
        sid.append(d['s'])
if not sid:
    np.savez_compressed(a.out, emax=np.float64(a.emax), n_total=np.int64(json.load(open(a.tag + '.engine.json'))['agg']['shots']),
                        n_rows=np.int64(0), s=np.zeros(0, np.int64), D=np.int64(D_), F=np.zeros(0), FZt=np.zeros(0), gX=np.zeros(0),
                        WpZ=np.zeros((0, 2)), WtZ=np.zeros((0, 2)))
    print('done: 0 selected rows'); sys.exit(0)
sh, fin = g3m.lean_load(A, jl)
assert len(sid) == len(want), ('selected rows missing from the records', len(sid), len(want))
assert sh['ok'].all(), 'a selected row is not catalyst-accepted under lean_load'
idx = np.flatnonzero(sh['ok'])
if a.limit:
    idx = idx[:a.limit]
S = len(idx)
sid = np.array(sid, dtype=np.int64)
assert len(sid) == len(sh['ok'])
try:
    seed = C.seed_of(a.tag)
except Exception:            # other agents' chunk names (e.g. R7H's lH5h_s7991801): seed from the name's digits
    import re as _re
    seed = int(_re.findall(r'(\d+)', os.path.basename(a.tag))[-1])
gseed = a.gseed if a.gseed is not None else seed * 7 + 1 + 1000 * D_
n_total = int(json.load(open(a.tag + '.engine.json'))['agg']['shots'])
print('loaded %d rows, %d accepted (%.0fs)' % (len(sid), S, time.time() - t0), flush=True)
sc = M.Gs.sampling_circuit()
nS = G.R0 * G.C0


def sample_block(fx, fz, k):
    """g3m's sample_growth for one block of at most 4096 shots with the stim seed of batch k"""
    n = fx.shape[0]
    B = 4096
    sim = stim.FlipSimulator(batch_size=B, disable_stabilizer_randomization=True, num_qubits=G.nq_local,
                             seed=int(gseed) * 1000003 + k)
    sim.do(M.Gs.prep)
    mx = np.zeros((nS, B), dtype=np.bool_); mz = np.zeros((nS, B), dtype=np.bool_)
    mx[:, :n] = fx.T.astype(bool); mz[:, :n] = fz.T.astype(bool)
    if mx.any():
        sim.broadcast_pauli_errors(pauli='X', mask=mx)
    if mz.any():
        sim.broadcast_pauli_errors(pauli='Z', mask=mz)
    sim.do(sc)
    return sim.get_detector_flips()[:, :n].T.astype(np.uint8), sim.get_observable_flips()[:, :n].T.astype(np.uint8)


def handover(s, D, I):
    IM = M.IM[s]; m = A.m[s]
    msyn = m.syndromes(D)
    if m.flag_cols:
        msyn[:, m.flag_cols] = 0
    gsyn = I[:, IM.sel].copy(); iv = gsyn[:, IM.g_cols].copy()
    msyn[:, IM.final_cols] = iv; gsyn[:, IM.g_cols] = 0
    return IM.infer(msyn, gsyn), iv


def grow_block(D, fx, fz, psi, k):
    Sb = D.shape[0]
    mZl, mXl = M.oi.m_last(D, fx, fz)
    det, obs = sample_block(fx, fz, k)
    import sample
    I = sample.apply_refs(G, det, mZl, mXl)
    sz = M.JZ.syndromes('Z', D, I)
    pZ, gZ, WpZ = zsplit_t.decode_gap_w(M.JZ.m['Z'], sz)
    uX, _ = handover('X', D, I)
    pX, gX, xi = M.XSW.decode(D, I, uX, exs=[[] for _ in range(Sb)])
    aX = (obs[:, 0] ^ pX).astype(np.uint8)
    b = (obs[:, 1] ^ pZ).astype(np.uint8)
    F = fidelity(psi, aX, b)
    uZ, _ = handover('Z', D, I)
    M.ZS.wcache = {}
    exs = [M.TE.extras(D[i]) for i in range(Sb)]
    pZt, gZt, zi = M.ZS.decode(D, I, uZ, exs=exs)
    bt = (obs[:, 1] ^ pZt).astype(np.uint8)
    FZt = fidelity(psi, aX, bt)
    # fidelities of the four residual classes (for any later decision rule): Fab[:, a, b] with a, b the residual bits
    Fab = np.zeros((Sb, 2, 2))
    for x in (0, 1):
        for z in (0, 1):
            Fab[:, x, z] = fidelity(psi, np.full(Sb, x, np.uint8), np.full(Sb, z, np.uint8))
    return dict(F=F, FZt=FZt, gX=gX, gZ=gZ, gZt=gZt, WX=xi['W'], WpZ=WpZ, WtZ=zi['W'], ovX=xi['overflow'],
                ovZ=zi['overflow'], has_ex=zi['has_ex'], nvarX=xi['nvar'].astype(np.int32), aX=aX, pX=pX.astype(np.uint8),
                pZ=pZ.astype(np.uint8), pZt=pZt.astype(np.uint8), obsX=obs[:, 0], obsZ=obs[:, 1],
                nfg=det.sum(axis=1).astype(np.int16), Fab=Fab, Dp=np.packbits(D, axis=1), Ip=np.packbits(I, axis=1))


ck = a.out + '.ckpt'
os.makedirs(ck, exist_ok=True)
outs = []
B = a.block
for b0 in range(0, S, B):
    k = b0 // 4096
    cf = os.path.join(ck, 'b%d.npz' % k)
    o = None
    if os.path.exists(cf):
        try:
            z = np.load(cf)
            o = {kk: z[kk] for kk in z.files}
            if len(o['F']) != min(S, b0 + B) - b0:
                o = None
        except Exception:
            o = None
    if o is None:
        sl = idx[b0:b0 + B]
        t1 = time.time()
        o = grow_block(sh['D'][sl], sh['fx'][sl], sh['fz'][sl], sh['psi'][sl], k)
        np.savez(cf + '.tmp.npz', **o)
        os.replace(cf + '.tmp.npz', cf)
        print('block %d: %d shots %.0fs' % (k, len(sl), time.time() - t1), flush=True)
    outs.append(o)
res = dict(emax=np.float64(a.emax), n_total=np.int64(n_total), n_rows=np.int64(len(sid)), idx=idx.astype(np.int64), s=sid[idx], D=np.int64(D_),
           gseed=np.int64(gseed), ndet=np.int64(A.ndet), nI=np.int64(len(G.dets)), psi=sh['psi'][idx],
           fx=np.packbits(sh['fx'][idx], axis=1), fz=np.packbits(sh['fz'][idx], axis=1))
if outs:
    for kk in outs[0]:
        res[kk] = np.concatenate([o[kk] for o in outs])
np.savez_compressed(a.out, **res)
for f in os.listdir(ck):
    os.remove(os.path.join(ck, f))
os.rmdir(ck)
nb = int((1 - res['F'] > 1e-6).sum()) if S else 0
print('done: %d shots, %d failures (prod), %.0fs' % (S, nb, time.time() - t0), flush=True)
