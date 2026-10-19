"""Set-3 pass followed by its growth into a 15 x 15 rotated surface code, no ideal round in between (agent G3).

For every chunk of pass shots (engine records <tag>.jsonl.gz, totals <tag>.engine.json) and every shot that passes
the catalyst-side checks of the production policy (post/soft.py tl2s, as t60t.py / t60b.py), the growth circuit of
growth.py is simulated in stim with the pass's final Pauli frame (fx, fz) injected on the outer data, and the shot is
decoded with the joint decoder:

  Z sector (Z errors, X checks, observable Xbar): matching with the complementary gap (post/mirror.py
     make_gap_matching / decode_gap) on the detector error model of the pass mirror without its ideal final round
     joined to the growth (joint.py).  Exact minimum weight per class on that graph: the observable is a boundary
     observable there (no edge conflicts).
  X sector (X errors, Z checks, observable gate-1 reference xor Zbar): the pass's X observable is time dependent,
     matching cannot hold it (36 conflicting edges of total probability 0.15 per shot on the dev17l pass alone, 225
     with the growth), so we decode by splitting at the hand-over point (xsplit.py): pass part with the production
     LiftGap2 (exact on the 4-sheet lift), growth part with the v9 escape matching, the hand-over syndrome from
     matching on the split graph (interface.py) and every assignment of the S checks with a hand-over defect
     enumerated; joint weight per class = minimum over the assignments.
The catalyst side is post-selected as in production.  The exact output fidelity is F = |<omega^2| X^a Z^b psi>|^2
with a = (Zbar of the final frame, from stim, which contains zbar.fx) xor pred_X, b likewise (post/decoders.fidelity).

Output per chunk: <out>/<design>.<noise>.<p>.s<seed>.npz (see FIELDS) and a .json summary.

    python3 g3run.py <design> <noise> <p> [--chunks i,j,..] [--out DIR] [--skip-done] [--nonoise] [--zfact]
"""
import argparse
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import growth  # noqa: E402
import interface  # noqa: E402
import passdec  # noqa: E402
import sample  # noqa: E402
from post.mirror import _gap_dem, decode_gap, make_gap_matching  # noqa: E402
from post.decoders import fidelity  # noqa: E402

FIELDS = """
n_total        attempts of the chunk (engine agg.shots, aborted shots included)
n_records      non-aborted records of the chunk;  idx: positions (record order) of the catalyst-accepted shots
F              exact output fidelity with the growth and the joint decoder's correction
gX, gZ         joint complementary gaps (dB); acceptance = catalyst checks and min(gX, gZ) >= cut
est            0.75 / (1 + 10^(gX/10)) + 1 / (1 + 10^(gZ/10)), an alternative score (lower = better)
gXu, Fu        X sector with the matching hand-over only (no enumeration), for reference
F0 gX0 gZ0 pwX0 pwZ0   pass alone with its ideal final round (production npz of the chunk), for reference
nvarX nuX nIX  hand-over assignments evaluated, hand-over edges used by the interface matching, X-sector hand-over
               defects I_t
nfg            fired growth detectors (both sectors);  seed: stim seed of the growth sampling
(--nonoise: F_pm, gZ_pm = pass alone, production X decision and matching Z decision;  --zfact: Ffz, gZfz, gZp,
 gZg, pwZp, nuZ = the split decoder in the Z sector too)
"""


class Point:
    """Per design point: models shared by all chunks."""

    def __init__(self, name, noise, p, q, nonoise=False):
        self.name, self.noise, self.p, self.q = name, noise, p, float(q)
        self.kind = C.DESIGNS[name][1]
        self.pir = C.pir_path(name, noise, p)
        self.oi = C.OuterInfo(self.pir)
        R0, C0 = self.oi.R, self.oi.C
        assert '%dx%d' % (R0, C0) == C.DESIGNS[name][2], (R0, C0, C.DESIGNS[name][2])
        self.G = growth.Growth(R0, C0, 15, 5, noise, float(p))
        self.nonoise = nonoise
        self.Gs = growth.Growth(R0, C0, 15, 5, noise, float(p), zero_noise=True) if nonoise else self.G
        self.A = passdec.make_analyzer(self.pir, self.q)
        self.IM = {s: interface.InterfaceMatcher(s, self.A.m[s], self.G, self.oi) for s in 'XZ'}
        self.GD = {}
        for s in 'XZ':
            circ, sel = self.G.standalone_circuit(s)
            self.GD[s] = (_gapm(circ), np.array(sel, dtype=np.int64))
        import xsplit
        mg, sel = self.GD['X']
        self.XS = xsplit.XSplit(self.A, self.IM['X'], mg, sel, self.oi, mode='all', rset='defects', rmax=6)
        import joint
        self.JZ = joint.JointModel(self.pir, self.G, self.q, oi=self.oi, growth=True, sectors='Z')
        nb = make_gap_matching(self.JZ.m['Z'], self.JZ.m['Z'].flag_cols)
        assert nb == 0, nb


class _M:
    def __init__(self, circ):
        self.circuit = circ
        self.notes = {}
        self.det_src = []

    def graphlike_dem(self):
        return self.circuit.detector_error_model(decompose_errors=True, approximate_disjoint_errors=True)


def _gapm(circ):
    import pymatching
    m = _M(circ)
    dem, nd, nbad, pbad, T, tw = _gap_dem(m)
    assert nbad == 0
    m.gap_decoder = pymatching.Matching.from_detector_error_model(dem)
    m.gap_nd, m.gap_T, m.gap_twins = nd, T, {}
    return m


def cal(g):
    return 1.0 / (1.0 + 10.0 ** (np.asarray(g, float) / 10.0))


def process_chunk(P, tag, n_total, npz, out_dir, seed=None, zfact=False, limit=None):
    t0 = time.time()
    c0 = time.process_time()
    oi, G, A = P.oi, P.G, P.A
    seed = C.seed_of(tag) if seed is None else seed
    jl, tmp = C.plain_jsonl(tag)
    try:
        A, sh = passdec.load_pass(P.pir, jl, P.q, A=P.A)
    finally:
        if tmp:
            os.remove(jl)
    idx = np.flatnonzero(sh['ok'])
    if limit:
        idx = idx[:limit]           # smoke tests only (n_total then no longer matches the shots)
    S = len(idx)
    D = sh['D'][idx]
    fx, fz, psi = sh['fx'][idx], sh['fz'][idx], sh['psi'][idx]
    tm = dict(load=time.time() - t0)
    # growth with the pass frame injected; joint detector values (first-round references xor m_last)
    t1 = time.time()
    mZ, mX = oi.m_last(D, fx, fz)
    gseed = seed * 7 + 1
    det, obs = sample.sample_growth(P.Gs, fx, fz, gseed)
    I = sample.apply_refs(G, det, mZ, mX)
    tm['growth_sim'] = time.time() - t1

    def handover(s):
        """interface matching of sector s: u (S, K), the joint values I_t of its S checks"""
        IM = P.IM[s]
        m = A.m[s]
        msyn = m.syndromes(D)
        if m.flag_cols:
            msyn[:, m.flag_cols] = 0
        gsyn = I[:, IM.sel].copy()
        iv = gsyn[:, IM.g_cols].copy()
        msyn[:, IM.final_cols] = iv
        gsyn[:, IM.g_cols] = 0
        return IM.infer(msyn, gsyn), iv

    # X sector: split decoding with the hand-over values enumerated (xsplit.py): pass part = production LiftGap2,
    # growth part = v9 escape matching, hand-over = interface matching u and every assignment on R = {I_t or u_t}
    t1 = time.time()
    uX, ivX = handover('X')
    pX, gX, xinfo = P.XS.decode(D, I, uX)
    tm['x_sector'] = time.time() - t1
    # Z sector: matching with the complementary gap on the joint DEM
    t1 = time.time()
    sz = P.JZ.syndromes('Z', D, I)
    pZ, gZ = decode_gap(P.JZ.m['Z'], sz)
    tm['z_sector'] = time.time() - t1
    a = (obs[:, 0] ^ pX).astype(np.uint8)
    b = (obs[:, 1] ^ pZ).astype(np.uint8)
    F = fidelity(psi, a, b) if S else np.zeros(0)
    Fu = fidelity(psi, (obs[:, 0] ^ xinfo['predu']).astype(np.uint8), b) if S else np.zeros(0)
    out = dict(n_total=np.int64(n_total), n_records=np.int64(len(sh['ok'])), idx=idx.astype(np.int32),
               F=F, gX=gX, gZ=gZ, est=0.75 * cal(gX) + cal(gZ), gXu=xinfo['gapu'], Fu=Fu,
               nvarX=xinfo['nvar'].astype(np.int16), nuX=uX.sum(axis=1).astype(np.int16),
               nIX=ivX.sum(axis=1).astype(np.int16), nfg=det.sum(axis=1).astype(np.int16), seed=np.int64(gseed))
    Dp = D.copy()
    PD = None
    # optional comparison: the factorized decoder in the Z sector too
    if zfact:
        t1 = time.time()
        uZ, ivZ = handover('Z')
        for k, t in enumerate(P.IM['Z'].checks):
            Dp[:, oi.final[('X', t)][0]] = ivZ[:, k] ^ uZ[:, k]
        PD = passdec.PassDecoder(A, P.pir, P.q, P.kind, D_fit=D)
        for k, t in enumerate(P.IM['X'].checks):
            Dp[:, oi.final[('Z', t)][0]] = ivX[:, k] ^ uX[:, k]
        rp = PD.decode(Dp, fx, fz, psi)
        mgz, selz = P.GD['Z']
        gsz = I[:, selz].copy()
        gsz[:, P.IM['Z'].g_cols] = uZ
        pZg, gZg = decode_gap(mgz, gsz)
        bf = (obs[:, 1] ^ rp['pZ'] ^ pZg).astype(np.uint8)
        out.update(Ffz=(fidelity(psi, a, bf) if S else np.zeros(0)), gZfz=np.minimum(rp['gZ'], gZg), gZp=rp['gZ'],
                   gZg=gZg, pwZp=rp['pwZ'], nuZ=uZ.sum(axis=1).astype(np.int16))
        tm['zfact'] = time.time() - t1
    if P.nonoise:
        # validation (c): pass-alone decisions of the same decoder family (production X, matching Z on the pass
        # mirror with its ideal final round)
        PD = passdec.PassDecoder(A, P.pir, P.q, P.kind, D_fit=D)
        pX0, gX00, _ = PD.decode_x(D)
        mz = A.m['Z']
        s0 = mz.syndromes(D)
        if mz.flag_cols:
            s0[:, mz.flag_cols] = 0
        pZ0m, gZ0m = decode_gap(mz, s0)
        a0 = ((fx[:, A.zbar_pos].sum(axis=1) % 2) ^ pX0).astype(np.uint8)
        b0 = ((fz[:, A.xbar_pos].sum(axis=1) % 2) ^ pZ0m).astype(np.uint8)
        out.update(F_pm=(fidelity(psi, a0, b0) if S else np.zeros(0)), gZ_pm=gZ0m)
    # pass-alone reference (production npz)
    if npz is not None and os.path.exists(npz):
        z = np.load(npz)
        if len(z['F']) == len(np.flatnonzero(sh['ok'])):
            out.update(F0=z['F'][:S], gX0=z['gX'][:S], gZ0=z['gZ'][:S], pwX0=z['pwX'][:S], pwZ0=z['pwZ'][:S])
    os.makedirs(out_dir, exist_ok=True)
    base = os.path.join(out_dir, '%s.%s.%s.s%d' % (P.name, P.noise, P.p, seed))
    np.savez_compressed(base + '.npz', **out)
    fail = (1 - F > 1e-6)
    tm['total'] = time.time() - t0
    summ = dict(tag=os.path.basename(tag), n_total=int(n_total), n_records=int(len(sh['ok'])), n_ok=int(S),
                fails_gap0=int(fail.sum()),
                fails_pass_only=int((1 - out['F0'] > 1e-6).sum()) if 'F0' in out else None,
                nuX_mean=float(out['nuX'].mean()) if S else 0.0, nvarX_mean=float(out['nvarX'].mean()) if S else 0.0,
                fired_growth_mean=float(out['nfg'].mean()) if S else 0.0, seconds=tm,
                cpu_seconds=time.process_time() - c0)
    if 'F0' in out:
        summ['F_equal_pass_only'] = int((np.abs(out['F'] - out['F0']) < 1e-12).sum())
    if 'F_pm' in out:
        summ['F_equal_pass_only_prodX_matchZ'] = int((np.abs(out['F'] - out['F_pm']) < 1e-12).sum())
        summ['gapZ_equal_pass_only_matchZ'] = int((np.abs(np.minimum(out['gZ'], 1e9) - out['gZ_pm']) < 1e-6).sum())
    json.dump(summ, open(base + '.json', 'w'), indent=1)
    return summ


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('design')
    ap.add_argument('noise')
    ap.add_argument('p')
    ap.add_argument('--chunks', default=None, help='comma list of chunk indices (default: all)')
    ap.add_argument('--out', default=C.G3)
    ap.add_argument('--nonoise', action='store_true', help='growth sampled without noise (validation c)')
    ap.add_argument('--zfact', action='store_true', help='also run the factorized decoder in the Z sector (comparison)')
    ap.add_argument('--skip-done', action='store_true')
    ap.add_argument('--limit', type=int, default=None, help='first N catalyst-accepted shots only (smoke tests)')
    a = ap.parse_args()
    chs = C.chunks(a.design, a.noise, a.p)
    if a.chunks:
        chs = [chs[int(i)] for i in a.chunks.split(',')]
    Ps = {}
    for tag, nt, npz, q in chs:
        base = os.path.join(a.out, '%s.%s.%s.s%d' % (a.design, a.noise, a.p, C.seed_of(tag)))
        if a.skip_done and os.path.exists(base + '.npz') and os.path.exists(base + '.json'):
            print('skip', base, flush=True)
            continue
        qf = float(q)
        if qf not in Ps:
            t0 = time.time()
            Ps[qf] = Point(a.design, a.noise, a.p, qf, nonoise=a.nonoise)
            print('models for q=%g built in %.0fs' % (qf, time.time() - t0), flush=True)
        r = process_chunk(Ps[qf], tag, nt, npz, a.out, zfact=a.zfact, limit=a.limit)
        print(json.dumps(r), flush=True)


if __name__ == '__main__':
    main()
