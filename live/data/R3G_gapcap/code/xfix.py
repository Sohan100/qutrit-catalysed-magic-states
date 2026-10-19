"""R3G_gapcap: re-decode the shots whose hand-over set R of the split decoders has more than 6 checks, with the wide
enumeration of splitwide.SplitWide (every assignment on R up to |R| = 12, else every J within distance 3 of u).
Only those shots change; every other shot keeps the reference decode.

    python3 xfix.py <tag> <pir> <q> <noise> <mode A|R|GB> <ref npz> <out npz> [--rec] [--rfull 12] [--dmax 3]
Output: pos (positions in the reference set of the re-decoded shots), selX, selZ (which sectors were re-decoded),
W6X W6Z (class weights with the standard rmax = 6 enumeration, checked against the reference), WwX WwZ (wide
enumeration), obsX obsZ (growth observable flips), psi, nRX nRZ (|R|).
"""
import argparse
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import ppgap2 as P2  # noqa: E402


def run(tag, pir, q, noise, mode, ref, out, rec=False, rfull=12, dmax=3, work=None, p='0.001', thr=6):
    t0 = time.time()
    import sample
    import g3run
    import zsplit_t
    import splitwide
    from post.liftgap_t import TransientExtras
    work = work or os.path.join(os.path.dirname(out), 'work')
    M = P2.Models(pir, q, noise, p, work, joint_check=False)
    A = M.A
    GD = {}
    for s in 'XZ':
        circ, gsel = M.G.standalone_circuit(s)
        GD[s] = (g3run._gapm(circ), np.array(gsel, dtype=np.int64))
    nout = len(A.outer['data_ids'])
    jl = tag + '.jsonl' if os.path.exists(tag + '.jsonl') else tag + '.jsonl.gz'
    r = P2.stream_rows(jl, A.ndet, nout)
    D = r['D']
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    psok = ~D[:, ps].any(axis=1)
    lam_raw, syn0 = A.catfinal.decode(r['fin'], correct=False)
    ok = psok & A.cser.accept_matrix2(D) & syn0 & (lam_raw == 1)
    z = np.load(ref)
    seed = P2.seed_of(tag)
    TE = TransientExtras(pir, M.lg['Z'], A.m['Z'], M.q, kappa=0.2, scale=1.0)
    TE.fit(D[ok])
    if not rec:
        idx = np.flatnonzero(ok)
        ridx = z['p_idx'] if 'p_idx' in z.files else z['idx']
        assert np.array_equal(ridx, idx), 'idx differs'
        gseed = seed * 7 + 1
        exs_all = None
        Ax = A
    else:
        from catpost import CatPosterior
        cz = np.load(ref.replace('.r2iG.npz', '.r2iC.npz'))
        CP = CatPosterior(pir, M.lg['Z'], A.m['Z'], M.q, catfinal=A.catfinal, kappa_m=0.5, max_missing=2, max_resid=0)
        CP.fit(D[ok])
        keep, exs_all = [], []
        for i in cz['idx_rec']:
            inf = CP.explain2(D[i], r['fin'][i], bool(syn0[i]), int(lam_raw[i]))
            if inf is None or inf['lam'] != 1 or inf['est_cat'] >= P2.CAP:
                continue
            exs_all.append(inf['extras'])
            keep.append(i)
        idx = np.array(keep, dtype=np.int64)
        assert np.array_equal(idx, z['r_idx']), 'recovered set differs'
        gseed = seed * 7 + 3
        M.lgX_rec()
        Ax = M.A2
    S = len(idx)
    Dk = D[idx]
    fx, fz, psi = r['fx'][idx], r['fz'][idx], r['psi'][idx]
    del r
    pre = ('r_' if rec else ('p_' if 'p_gZ' in z.files else ''))
    ref_obs = z[pre + 'obsZ'][:S]
    if mode == 'A':
        layout = None
    elif mode == 'R':
        layout = P2.detect_layout(M.Gs, M.sc, fx, fz, gseed, ref_obs)
        assert layout != 'none'
    else:
        layout = int(mode)
    # decoders: standard (rmax 6) and wide, per sector (X: production LiftGap2 of the analyzer, no extras;
    # Z: LiftGap2 with the shot's transient / posterior extras), as R2I stage_impl / A's g3cand
    dec = {}
    for s in 'XZ':
        mg, gsel = GD[s]
        lg = Ax.m['X'].ilp if s == 'X' else M.lg['Z']
        Aa = Ax if s == 'X' else A
        dec[(s, 6)] = zsplit_t.ZSplitT(Aa, M.IM[s], mg, gsel, M.oi, lg, None, soft=False, sector=s)
        dec[(s, 'w')] = splitwide.SplitWide(Aa, M.IM[s], mg, gsel, M.oi, lg, None, soft=False, sector=s,
                                            rfull=rfull, dmax=dmax)
    res = {k: [] for k in ('pos', 'selX', 'selZ', 'W6X', 'W6Z', 'WwX', 'WwZ', 'ov6X', 'ov6Z', 'ovwX', 'ovwZ', 'obsX',
                           'obsZ', 'psi', 'nRX', 'nRZ')}
    nobs_bad = 0
    nsel = 0
    for b, (s0, s1, sd) in enumerate(P2.units(S, gseed, layout)):
        det, obs = P2.sample_block(M.Gs, M.sc, fx[s0:s1], fz[s0:s1], sd)
        nobs_bad += int((obs[:, 1] != ref_obs[s0:s1]).sum())
        Db = Dk[s0:s1]
        mZl, mXl = M.oi.m_last(Db, fx[s0:s1], fz[s0:s1])
        I = sample.apply_refs(M.G, det, mZl, mXl)
        hv = {}
        nR = {}
        for s in 'XZ':
            u, iv = M.handover(s, Db, I)
            hv[s] = u
            nR[s] = (iv | u).sum(axis=1)
        loc = np.flatnonzero((nR['X'] > thr) | (nR['Z'] > thr))
        if not len(loc):
            continue
        nsel += len(loc)
        out_s = {}
        for s in 'XZ':
            if s == 'X':
                exs = [[] for _ in loc]
            elif exs_all is None:
                exs = [TE.extras(Db[i]) for i in loc]
            else:
                exs = [exs_all[s0 + i] for i in loc]
            for kind in (6, 'w'):
                d = dec[(s, kind)]
                if s == 'Z':
                    d.TE = TE
                d.wcache = {}
                _, _, info = d.decode(Db[loc], I[loc], hv[s][loc], exs=exs)
                out_s[(s, kind)] = info['W']
                out_s[(s, kind, 'ov')] = info['overflow']     # pass part overflows at u: production gap 0
        res['pos'].append(s0 + loc)
        res['selX'].append(nR['X'][loc] > thr)
        res['selZ'].append(nR['Z'][loc] > thr)
        res['nRX'].append(nR['X'][loc].astype(np.int16))
        res['nRZ'].append(nR['Z'][loc].astype(np.int16))
        for s in 'XZ':
            res['W6' + s].append(out_s[(s, 6)])
            res['Ww' + s].append(out_s[(s, 'w')])
            res['ov6' + s].append(out_s[(s, 6, 'ov')])
            res['ovw' + s].append(out_s[(s, 'w', 'ov')])
        res['obsX'].append(obs[loc, 0])
        res['obsZ'].append(obs[loc, 1])
        res['psi'].append(psi[s0:s1][loc])
        print('unit %d: %d re-decoded (%.0fs)' % (b, len(loc), time.time() - t0), flush=True)
    outd = dict(seed=np.int64(seed), rec=np.int64(rec), n_set=np.int64(S), rfull=rfull, dmax=dmax)
    for k, v in res.items():
        outd[k] = np.concatenate(v) if v else np.zeros(0)
    np.savez_compressed(out + '.tmp.npz', **outd)
    os.replace(out + '.tmp.npz', out)
    # checks: the rmax-6 decode reproduces the reference split weights of these shots
    msg = 'obs mismatches %d of %d; re-decoded %d' % (nobs_bad, S, nsel)
    if nsel:
        pos = outd['pos']
        if (pre + 'WX') in z.files:
            d6 = np.abs(np.minimum(outd['W6X'], 1e9) - np.minimum(z[pre + 'WX'][pos], 1e9)).max()
            msg += '; X rmax-6 vs reference WX max diff %.3g' % d6
        elif 'gX' in z.files:
            W = outd['W6X']
            g = np.where(outd['ov6X'], 0.0, np.abs(W[:, 1] - W[:, 0]) * 10 / np.log(10))
            d6 = np.abs(np.minimum(g, 998) - np.minimum(z['gX'][pos], 998)).max()
            msg += '; X rmax-6 gap vs reference gX max diff %.3g' % d6
        if (pre + 'WtZ') in z.files:
            d6 = np.abs(np.minimum(outd['W6Z'], 1e9) - np.minimum(z[pre + 'WtZ'][pos], 1e9)).max()
            msg += '; Z rmax-6 vs reference WtZ max diff %.3g' % d6
        ch = {s: int(((outd['Ww' + s][:, 1] < outd['Ww' + s][:, 0]) != (outd['W6' + s][:, 1] < outd['W6' + s][:, 0])).sum()) for s in 'XZ'}
        msg += '; decisions changed X %d Z %d' % (ch['X'], ch['Z'])
    print(msg + '; total %.0fs' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    for k in ('tag', 'pir', 'q', 'noise', 'mode', 'ref', 'out'):
        ap.add_argument(k)
    ap.add_argument('--rec', action='store_true')
    ap.add_argument('--rfull', type=int, default=12)
    ap.add_argument('--dmax', type=int, default=3)
    ap.add_argument('--work', default=None)
    a = ap.parse_args()
    run(a.tag, a.pir, a.q, a.noise, a.mode, a.ref, a.out, rec=a.rec, rfull=a.rfull, dmax=a.dmax, work=a.work)
