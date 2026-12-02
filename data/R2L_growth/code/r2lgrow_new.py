"""Pass + growth of set 3b with growth-protocol variants (agent R2L_growth, decoder study round 2).

The production pipeline of c25/growth3/src/g3run.py (X sector XSplit, Z sector joint matching, cut on min(gX, gZ))
and A's candidate ZM (per class min of the joint matching and ZSplitT weights, code A_growth3/code/zsplit_t.py),
run on the growth circuit of growthv.GrowthV (variant 'base' = the production growth exactly).

    python3 r2lgrow.py <design> <noise> <p> --var NAME --tags TAG[,TAG..] --out DIR [--reps K] [--work DIR]
                       [--no-zt] [--prod-npz-dir DIR]
    TAG = engine chunk path without extension (needs TAG.engine.json, TAG.jsonl(.gz), TAG.jsonl.q<q>.npz)

Growth seeds: rep r of chunk seed s uses s*7+1 + r*1000003 (rep 0 = the production seed).
Output <out>/<design>.<noise>.<p>.s<seed>.<var>.r<rep>.npz with the fields of A's cand npz (idx, n_total, F, gX, gZ,
WpZ, WtZ, FZt, gZt, ovZ, has_ex, F0, gX0, gZ0, obsX, obsZ, aX, nfg, seed) plus det_zone (fired growth detectors in
the first growth rounds near S, for post-selection rules) and qubit-round counts.
"""
import argparse
import glob
import json
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
G3SRC = os.environ.get('G3SRC') or next(p for p in ('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src',
                                                    '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src') if os.path.isdir(p))
ACODE = os.environ.get('ACODE') or next(p for p in ('@QCAT_ROOT@/data/A_growth3/code',
                                                    '@QCAT_ROOT@/data/A_growth3/code') if os.path.isdir(p))
sys.path.insert(0, G3SRC)
sys.path.insert(0, ACODE)
sys.path.insert(0, HERE)
import common as C  # noqa: E402

VARS = {
    'base': dict(),
    'r3': dict(rounds=3), 'r8': dict(rounds=8),
    'pre1': dict(pre_rounds=1),
    'cornerX': dict(init='cornerX'),
    'diag': dict(init='diag'),
    'center': dict(place='center'),
    'center_diag': dict(place='center', init='diag'),
    'two11': dict(steps=[(11, 2)]),
    'two11_diag': dict(steps=[(11, 2)], init='diag'),
    'mirror': dict(mirror=True), 'off1': dict(place='off1'), 'off2': dict(place='off2'), 'off2d': dict(place='off2', init='diag'), 'center_mirror': dict(place='center', mirror=True),
    'seqR1': dict(steps=[(7, 15, 1)]), 'seqD1': dict(steps=[(15, 7, 1)]),
    'seqR2': dict(steps=[(7, 15, 2)]), 'seqD2': dict(steps=[(15, 7, 2)]),
}


def make_growth(var, R0, C0, noise, p):
    import growthv
    kw = dict(VARS[var])
    rounds = kw.pop('rounds', 5)
    return growthv.GrowthV(R0, C0, 15, rounds, noise, float(p), **kw)


def setup_work(work):
    d = os.path.join(work, 'p%d' % os.getpid())
    os.makedirs(d, exist_ok=True)
    C.G3 = d
    C.TMP = os.path.join(d, 'tmp')
    return d


class PointV:
    """g3run.Point with a given growth object."""

    def __init__(self, name, noise, p, q, G):
        import g3run
        import interface
        import joint
        import passdec
        import xsplit
        from post.mirror import make_gap_matching
        self.name, self.noise, self.p, self.q = name, noise, p, float(q)
        self.kind = C.DESIGNS[name][1]
        self.pir = C.pir_path(name, noise, p)
        self.oi = C.OuterInfo(self.pir)
        self.G = G
        self.A = passdec.make_analyzer(self.pir, self.q)
        self.IM = {s: interface.InterfaceMatcher(s, self.A.m[s], self.G, self.oi) for s in 'XZ'}
        self.GD = {}
        for s in 'XZ':
            circ, sel = self.G.standalone_circuit(s)
            self.GD[s] = (g3run._gapm(circ), np.array(sel, dtype=np.int64))
        mg, sel = self.GD['X']
        self.XS = xsplit.XSplit(self.A, self.IM['X'], mg, sel, self.oi, mode='all', rset='defects', rmax=6)
        self.JZ = joint.JointModel(self.pir, self.G, self.q, oi=self.oi, growth=True, sectors='Z')
        nb = make_gap_matching(self.JZ.m['Z'], self.JZ.m['Z'].flag_cols)
        assert nb == 0, nb


def qubit_rounds(G):
    """qubits (data + ancillas of the checks measured) summed over the noisy rounds of every stage"""
    tot = 0
    rows = []
    for (name, R, Cc, ro, co, rk), (dat, pls) in zip(G.geoms, G.stage_codes):
        n = len(dat) + len(pls)
        tot += n * rk
        rows.append((name, rk, n))
    return tot, rows


def zone_mask(G):
    """growth detectors of the first two growth rounds (rounds 0 and 1 of the first growth stage, the pre round if
    any excluded) whose check touches S's last row or column or lies within 2 of S (the seam zone)"""
    R0, C0, ro, co = G.R0, G.C0, G.ro, G.co
    first = min(d['round'] for d in G.dets if d.get('stage', 1) >= 1)
    m = np.zeros(len(G.dets), dtype=bool)
    for j, d in enumerate(G.dets):
        if d['kind'] == 'final' or d.get('stage', 1) < 1:
            continue
        if d['round'] > first + 1:
            continue
        i, jj = d['pos'] if 'pos' in d else (None, None)
        if i is None:
            pl = (G.zplaq if d['sector'] == 'X' else G.xplaq)[d['check']]
            i, jj = pl['i'], pl['j']
        # plaquette rows i..i+1, cols jj..jj+1; distance to S's bottom/right edges
        near_r = (ro + R0 - 3 <= i <= ro + R0) and (jj <= co + C0)
        near_c = (co + C0 - 3 <= jj <= co + C0) and (i <= ro + R0)
        if near_r or near_c:
            m[j] = True
    return m


REG = ['S', 'Sedge', 'seam', 'Rnear', 'Bnear', 'far']


def feat_cols(G):
    """column (0..35) of every growth detector for the per-shot features: sector X/Z x first three growth rounds x
    region (S interior, S edge row/col, seam, R near S, B near S, far); -1 = not a feature detector"""
    first = min(d['round'] for d in G.dets if d.get('stage', 1) >= 1)
    R0, C0, ro, co = G.R0, G.C0, G.ro, G.co
    col = np.full(len(G.dets), -1)
    for j, d in enumerate(G.dets):
        if d['kind'] == 'final' or d.get('stage', 1) < 1 or d['round'] - first > 2:
            continue
        i, jj = d['pos']
        cells = [(r, c) for r in (i, i + 1) for c in (jj, jj + 1) if 0 <= r < G.D and 0 <= c < G.D]
        inS = [ro <= r < ro + R0 and co <= c < co + C0 for r, c in cells]
        if all(inS):
            edge = any(r in (ro, ro + R0 - 1) or c in (co, co + C0 - 1) for r, c in cells) if G.place == 'center' else \
                any(r == ro + R0 - 1 or c == co + C0 - 1 for r, c in cells)
            reg = 'Sedge' if edge else 'S'
        elif any(inS):
            reg = 'seam'
        else:
            dr = min(min(abs(r - (ro - 1)), abs(r - (ro + R0))) for r, c in cells)
            dc = min(min(abs(c - (co - 1)), abs(c - (co + C0))) for r, c in cells)
            rows_in = all(ro <= r < ro + R0 for r, c in cells)
            cols_in = all(co <= c < co + C0 for r, c in cells)
            if rows_in and dc <= 1:
                reg = 'Rnear'
            elif cols_in and dr <= 1:
                reg = 'Bnear'
            else:
                reg = 'far'
        col[j] = (0 if d['sector'] == 'X' else 1) * 18 + (d['round'] - first) * 6 + REG.index(reg)
    return col


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('design')
    ap.add_argument('noise')
    ap.add_argument('p')
    ap.add_argument('--var', default='base')
    ap.add_argument('--tags', required=True)
    ap.add_argument('--out', required=True)
    ap.add_argument('--reps', type=int, default=1)
    ap.add_argument('--rep0', type=int, default=0)
    ap.add_argument('--work', default=None)
    ap.add_argument('--no-zt', action='store_true', help='skip ZSplitT (ZM unavailable)')
    ap.add_argument('--limit', type=int, default=None)
    ap.add_argument('--wait', type=float, default=0.0)
    ap.add_argument('--block', type=int, default=6000)
    ap.add_argument('--sub', type=int, default=1, help='process the shots in this many sub-blocks (memory)')
    a = ap.parse_args()
    setup_work(a.work or a.out)
    import passdec
    import sample
    from post.decoders import fidelity
    from post.liftgap import LiftGap2
    from post.liftgap_t import TransientExtras
    import zsplit_t
    os.makedirs(a.out, exist_ok=True)
    Ps = {}
    for tag in a.tags.split(','):
        t0 = time.time()
        while a.wait > 0 and time.time() - t0 < 60 * a.wait:
            ready = (os.path.exists(tag + '.jsonl.gz') and not os.path.exists(tag + '.jsonl')
                     and glob.glob(tag + '.jsonl.q*.npz') and os.path.exists(tag + '.engine.json'))
            if ready:
                break
            time.sleep(10)
        t0 = time.time()
        seed = C.seed_of(tag)
        nt = int(json.load(open(tag + '.engine.json'))['agg']['shots'])
        npz = sorted(glob.glob(tag + '.jsonl.q*.npz'))
        q = re.search(r'\.jsonl\.q([0-9.e+-]+)\.npz$', npz[0]).group(1)
        npz = npz[0]
        qf = float(q)
        if qf not in Ps:
            oi = C.OuterInfo(C.pir_path(a.design, a.noise, a.p))
            G = make_growth(a.var, oi.R, oi.C, a.noise, a.p)
            P = PointV(a.design, a.noise, a.p, qf, G)
            mZ = P.A.m['Z']
            P.lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
            mg, sel = P.GD['Z']
            P.ZS = zsplit_t.ZSplitT(P.A, P.IM['Z'], mg, sel, P.oi, P.lgZ, None, soft=False)
            P.zone = zone_mask(G)
            P.fcol = feat_cols(G)
            P.qr = qubit_rounds(G)
            Ps[qf] = P
            print('models built %.0fs, qubit-rounds %s, zone dets %d' % (time.time() - t0, P.qr, int(P.zone.sum())),
                  flush=True)
        P = Ps[qf]
        oi, G, A = P.oi, P.G, P.A
        jl, tmp = C.plain_jsonl(tag)
        try:
            A, sh = passdec.load_pass(P.pir, jl, P.q, A=P.A)
        finally:
            if tmp:
                os.remove(jl)
        idx = np.flatnonzero(sh['ok'])
        if a.limit:
            idx = idx[:a.limit]
        S = len(idx)
        n_records = len(sh['ok'])
        D = sh['D'][idx]
        fx, fz, psi = sh['fx'][idx], sh['fz'][idx], sh['psi'][idx]
        mZl, mXl = oi.m_last(D, fx, fz)
        TE = None
        if not a.no_zt:
            TE = TransientExtras(P.pir, P.lgZ, A.m['Z'], P.q, kappa=0.2, scale=1.0)
            TE.fit(sh['D'][np.flatnonzero(sh['ok'])])
            P.ZS.TE = TE
            P.ZS.wcache = {}
        del sh
        z0 = np.load(npz)
        nsub = max(1, a.sub)
        bounds = np.linspace(0, S, nsub + 1).astype(int)
        for rep in range(a.rep0, a.rep0 + a.reps):
            gseed = seed * 7 + 1 + rep * 1000003
            parts = []
            tm = dict(sim=0.0, z_prod=0.0, x_prod=0.0, z_cand=0.0)
            for bi in range(nsub):
                s0, s1 = int(bounds[bi]), int(bounds[bi + 1])
                Db, fxb, fzb, psib = D[s0:s1], fx[s0:s1], fz[s0:s1], psi[s0:s1]
                Sb = s1 - s0
                t1 = time.time()
                det, obs = sample.sample_growth(P.G, fxb, fzb, gseed if nsub == 1 else gseed + 7919 * (bi + 1))
                I = sample.apply_refs(G, det, mZl[s0:s1], mXl[s0:s1])
                tm['sim'] += time.time() - t1
                t1 = time.time()
                sz = P.JZ.syndromes('Z', Db, I)
                pZ, gZ, WpZ = g3cand_batched(lambda s_: zsplit_t.decode_gap_w(P.JZ.m['Z'], s_), Sb, sz, block=a.block)
                del sz
                tm['z_prod'] += time.time() - t1
                b = (obs[:, 1] ^ pZ).astype(np.uint8)

                def handover(s):
                    IM = P.IM[s]
                    m = A.m[s]
                    msyn = m.syndromes(Db)
                    if m.flag_cols:
                        msyn[:, m.flag_cols] = 0
                    gsyn = I[:, IM.sel].copy()
                    iv = gsyn[:, IM.g_cols].copy()
                    msyn[:, IM.final_cols] = iv
                    gsyn[:, IM.g_cols] = 0
                    return IM.infer(msyn, gsyn), iv
                t1 = time.time()
                uX, ivX = handover('X')
                pX, gX, xinfo = g3cand_batched(P.XS.decode, Sb, Db, I, uX, block=a.block)
                tm['x_prod'] += time.time() - t1
                aX = (obs[:, 0] ^ pX).astype(np.uint8)
                F = fidelity(psib, aX, b) if Sb else np.zeros(0)
                part = dict(nfg=det.sum(axis=1).astype(np.int16), gZ=gZ, WpZ=WpZ, gX=gX, F=F,
                            gXu=xinfo['gapu'], obsX=obs[:, 0].astype(np.uint8), obsZ=obs[:, 1].astype(np.uint8), aX=aX,
                            nzone=det[:, P.zone].sum(axis=1).astype(np.int16),
                            feat=np.stack([I[:, P.fcol == c].sum(axis=1) for c in range(36)], axis=1).astype(np.int8))
                if not a.no_zt:
                    t1 = time.time()
                    exs = [TE.extras(Db[i]) for i in range(Sb)]
                    uZ, ivZ = handover('Z')
                    pZt, gZt, zinfo = g3cand_batched(P.ZS.decode, Sb, Db, I, uZ, exs=exs, block=a.block)
                    del exs
                    tm['z_cand'] += time.time() - t1
                    bt = (obs[:, 1] ^ pZt).astype(np.uint8)
                    part.update(WtZ=zinfo['W'], FZt=fidelity(psib, aX, bt) if Sb else np.zeros(0), gZt=gZt,
                                has_ex=zinfo['has_ex'], ovZ=zinfo['overflow'])
                del det, I
                parts.append(part)
            out = {k: np.concatenate([pp[k] for pp in parts]) for k in parts[0]}
            out.update(n_total=np.int64(nt), n_records=np.int64(n_records), idx=idx.astype(np.int32),
                       seed=np.int64(gseed), psi=psi.astype(np.complex128), qr=np.int64(P.qr[0]), nsub=np.int64(nsub))
            if len(z0['F']) >= S:          # production pass-alone decode of the same shots (idx = first S ok shots)
                out.update(F0=z0['F'][:S], gX0=z0['gX'][:S], gZ0=z0['gZ'][:S], pwX0=z0['pwX'][:S], pwZ0=z0['pwZ'][:S])
            base = os.path.join(a.out, '%s.%s.%s.s%d.%s.r%d.npz' % (a.design, a.noise, a.p, seed, a.var, rep))
            np.savez_compressed(base, **out)
            fail = lambda F_: int((1 - F_ > 1e-6).sum())  # noqa: E731
            r = dict(tag=os.path.basename(tag), var=a.var, rep=rep, n_total=nt, n_ok=S, fails=fail(out['F']),
                     fails_zt=fail(out['FZt']) if 'FZt' in out else None,
                     seconds={k: round(v, 1) for k, v in tm.items()})
            print(json.dumps(r), flush=True)


def g3cand_batched(fn, n, *arrays, block=6000, **kw):
    outs = []
    for s0 in range(0, n, block):
        sl = slice(s0, min(n, s0 + block))
        args = [x[sl] for x in arrays]
        kw2 = {k: (v[sl] if isinstance(v, list) else v) for k, v in kw.items()}
        outs.append(fn(*args, **kw2))
    if not outs:
        return fn(*arrays, **kw)
    res = []
    for j in range(len(outs[0])):
        if isinstance(outs[0][j], dict):
            dd = {}
            for k in outs[0][j]:
                dd[k] = np.concatenate([o[j][k] for o in outs])
            res.append(dd)
        else:
            res.append(np.concatenate([o[j] for o in outs]))
    return tuple(res)


if __name__ == '__main__':
    main()
