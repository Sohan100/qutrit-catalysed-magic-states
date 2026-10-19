"""R6A_decide: R3G's xfix (wide hand-over enumeration of the growth split decoders, R3G_gapcap/code/xfix.py) ported to
the campaign's growth stage (R4V stack/stage_impl.py with STACK_GROWTH=off2d: R2L's growthv.GrowthV, place off2,
init diag).  The decode logic is xfix.run unchanged; the changes are
  - models from pp6.Models (pp6 = R3G's ppgap2 with the GrowthV placement and both zero-noise switches),
  - one parse of the engine record per chunk for the production and the recovered set, models cached per process,
  - a job mode that runs a list of chunks and skips finished outputs (resumable worker jobs).
On the Windows worker the growth samples of the campaign reproduce exactly (same stim build, layout 4096 = stage_impl
blocks of 4096 shots with stim seed (gseed + 1000 b) * 1000003): the run checks the Z observable flips and the
rmax-6 weights against the reference r2iG.npz.

    python xf6.py chunk <tag> <pir> <q> <noise> <layout> <ref r2iG.npz> <out prefix> [--sets prod,rec] [--work DIR]
    python xf6.py job <spec.json>
spec: {"pir": ..., "q": ..., "noise": ..., "layout": "4096", "work": DIR, "out_dir": DIR, "env": {..},
       "chunks": [{"tag": jsonl stem, "ref": r2iG path, "name": output basename}, ...]}
Outputs <out prefix>.pxf.npz (production set) and .rxf.npz (recovered set) with xfix's fields (pos, selX, selZ, W6X,
W6Z, WwX, WwZ, ov*, obsX, obsZ, psi, nRX, nRZ) and the checks (nobs_bad, d6X, d6Z, n_set, n_sel, RmaxX, RmaxZ).
"""
import argparse
import hashlib
import json
import os
import sys
import time
import traceback

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import pp6 as P2  # noqa: E402

_M = {}


def models(pir, q, noise, p, work):
    h = hashlib.md5()
    for ext in ('.pir', '.meta.json', '.outer.json', '.catalyst.json'):
        f = pir[:-4] + ext
        if os.path.exists(f):
            h.update(open(f, 'rb').read().replace(b'\r\n', b'\n'))   # rt_outer on Windows writes CRLF, same content
    key = (h.hexdigest(), float(q), noise, str(p), os.environ.get('STACK_GROWTH', 'base'),
           os.environ.get('R3G_ZERO_NOISE', '') + os.environ.get('R2I_ZERO_NOISE', ''))
    if key not in _M:
        _M.clear()
        t0 = time.time()
        M = P2.Models(pir, q, noise, p, work, joint_check=False)
        import g3run
        M.GD = {}
        for s in 'XZ':
            circ, gsel = M.G.standalone_circuit(s)
            M.GD[s] = (g3run._gapm(circ), np.array(gsel, dtype=np.int64))
        print('models built %.0fs (%s)' % (time.time() - t0, key[4]), flush=True)
        _M[key] = M
    return _M[key]


def load_chunk(M, tag, pir):
    from post.liftgap_t import TransientExtras
    A = M.A
    nout = len(A.outer['data_ids'])
    jl = tag + '.jsonl' if os.path.exists(tag + '.jsonl') else tag + '.jsonl.gz'
    t0 = time.time()
    r = P2.stream_rows(jl, A.ndet, nout)
    D = r['D']
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    psok = ~D[:, ps].any(axis=1)
    lam_raw, syn0 = A.catfinal.decode(r['fin'], correct=False)
    ok = psok & A.cser.accept_matrix2(D) & syn0 & (lam_raw == 1)
    TE = TransientExtras(pir, M.lg['Z'], A.m['Z'], M.q, kappa=0.2, scale=1.0)
    TE.fit(D[ok])
    print('loaded %s: %d rows, %d production-accepted (%.0fs)' % (os.path.basename(tag), D.shape[0], int(ok.sum()),
                                                                     time.time() - t0), flush=True)
    return dict(r=r, ok=ok, lam_raw=lam_raw, syn0=syn0, TE=TE, seed=P2.seed_of(tag))


def run_set(M, ch, pir, ref, out, rec, layout, rfull=12, dmax=3, thr=6):
    import sample
    import zsplit_t
    import splitwide
    t0 = time.time()
    A = M.A
    r, ok, TE = ch['r'], ch['ok'], ch['TE']
    D = r['D']
    z = np.load(ref)
    seed = ch['seed']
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
            inf = CP.explain2(D[i], r['fin'][i], bool(ch['syn0'][i]), int(ch['lam_raw'][i]))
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
    pre = ('r_' if rec else ('p_' if 'p_gZ' in z.files else ''))
    ref_obs = z[pre + 'obsZ'][:S] if (pre + 'obsZ') in z.files else None
    layout = None if layout in ('A', None) else int(layout)
    dec = {}
    for s in 'XZ':
        mg, gsel = M.GD[s]
        lg = Ax.m['X'].ilp if s == 'X' else M.lg['Z']
        Aa = Ax if s == 'X' else A
        dec[(s, 6)] = zsplit_t.ZSplitT(Aa, M.IM[s], mg, gsel, M.oi, lg, None, soft=False, sector=s)
        dec[(s, 'w')] = splitwide.SplitWide(Aa, M.IM[s], mg, gsel, M.oi, lg, None, soft=False, sector=s,
                                            rfull=rfull, dmax=dmax)
    res = {k: [] for k in ('pos', 'selX', 'selZ', 'W6X', 'W6Z', 'WwX', 'WwZ', 'ov6X', 'ov6Z', 'ovwX', 'ovwZ', 'obsX',
                           'obsZ', 'psi', 'nRX', 'nRZ')}
    nobs_bad = 0
    nsel = 0
    Rmax = {'X': 0, 'Z': 0}
    for b, (s0, s1, sd) in enumerate(P2.units(S, gseed, layout)):
        det, obs = P2.sample_block(M.Gs, M.sc, fx[s0:s1], fz[s0:s1], sd)
        if ref_obs is not None:
            nobs_bad += int((obs[:, 1] != ref_obs[s0:s1]).sum())
        Db = Dk[s0:s1]
        mZl, mXl = M.oi.m_last(Db, fx[s0:s1], fz[s0:s1])
        I = sample.apply_refs(M.G, det, mZl, mXl)
        hv, nR = {}, {}
        for s in 'XZ':
            u, iv = M.handover(s, Db, I)
            hv[s] = u
            nR[s] = (iv | u).sum(axis=1)
            Rmax[s] = max(Rmax[s], int(nR[s].max()) if len(nR[s]) else 0)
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
                out_s[(s, kind, 'ov')] = info['overflow']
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
    outd = dict(seed=np.int64(seed), rec=np.int64(rec), n_set=np.int64(S), rfull=rfull, dmax=dmax, fresh=np.int64(0),
                nobs_bad=np.int64(nobs_bad), n_sel=np.int64(nsel), RmaxX=np.int64(Rmax['X']), RmaxZ=np.int64(Rmax['Z']),
                var=os.environ.get('STACK_GROWTH', 'base'))
    for k, v in res.items():
        outd[k] = np.concatenate(v) if v else np.zeros(0)
    d6X = d6Z = 0.0
    nchX = nchZ = 0
    if nsel:
        pos = outd['pos']
        if (pre + 'WX') in z.files:
            d6X = float(np.abs(np.minimum(outd['W6X'], 1e9) - np.minimum(z[pre + 'WX'][pos], 1e9)).max())
        if (pre + 'WtZ') in z.files:
            d6Z = float(np.abs(np.minimum(outd['W6Z'], 1e9) - np.minimum(z[pre + 'WtZ'][pos], 1e9)).max())
        nchX = int(((outd['WwX'][:, 1] < outd['WwX'][:, 0]) != (outd['W6X'][:, 1] < outd['W6X'][:, 0])).sum())
        nchZ = int(((outd['WwZ'][:, 1] < outd['WwZ'][:, 0]) != (outd['W6Z'][:, 1] < outd['W6Z'][:, 0])).sum())
    outd['d6X'], outd['d6Z'] = np.float64(d6X), np.float64(d6Z)
    np.savez_compressed(out + '.tmp.npz', **outd)
    os.replace(out + '.tmp.npz', out)
    msg = ('%s %s: obs mismatches %d of %d; re-decoded %d; Rmax X %d Z %d; rmax-6 vs reference max diff X %.3g Z %.3g; '
           'decisions changed X %d Z %d; %.0fs' % (os.path.basename(out), 'rec' if rec else 'prod', nobs_bad, S, nsel,
                                                   Rmax['X'], Rmax['Z'], d6X, d6Z, nchX, nchZ, time.time() - t0))
    print(msg, flush=True)
    return msg


def run_chunk(tag, pir, q, noise, layout, ref, outp, sets=('prod', 'rec'), work=None, p='0.001'):
    work = work or os.path.join(os.path.dirname(outp), 'work')
    todo = [s for s in sets if not os.path.exists(outp + ('.pxf.npz' if s == 'prod' else '.rxf.npz'))]
    if not todo:
        print('done already', outp, flush=True)
        return []
    M = models(pir, q, noise, p, work)
    ch = load_chunk(M, tag, pir)
    msgs = []
    for s in todo:
        msgs.append(run_set(M, ch, pir, ref, outp + ('.pxf.npz' if s == 'prod' else '.rxf.npz'), s == 'rec', layout))
    return msgs


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'job':
        spec = json.load(open(sys.argv[2]))
        os.makedirs(spec['out_dir'], exist_ok=True)
        for k, v in spec.get('env', {}).items():
            os.environ[k] = v
        for c in spec['chunks']:
            outp = os.path.join(spec['out_dir'], c['name'])
            if not os.path.exists(c['ref']):
                print('no reference', c['ref'], flush=True)
                continue
            try:
                run_chunk(c['tag'], c.get('pir', spec['pir']), spec['q'], spec['noise'], spec.get('layout', '4096'),
                          c['ref'], outp, sets=tuple(c.get('sets', ('prod', 'rec'))), work=spec.get('work'),
                          p=spec.get('p', '0.001'))
            except Exception:
                tb = traceback.format_exc()
                print(tb, flush=True)
                with open(outp + '.xf6.err', 'a') as fh:
                    fh.write(time.ctime() + '\n' + tb + '\n')
        return
    ap = argparse.ArgumentParser()
    ap.add_argument('mode')
    for k in ('tag', 'pir', 'q', 'noise', 'layout', 'ref', 'out'):
        ap.add_argument(k)
    ap.add_argument('--sets', default='prod,rec')
    ap.add_argument('--work', default=None)
    ap.add_argument('--p', default='0.001')
    a = ap.parse_args()
    run_chunk(a.tag, a.pir, a.q, a.noise, a.layout, a.ref, a.out, sets=tuple(a.sets.split(',')), work=a.work, p=a.p)


if __name__ == '__main__':
    main()
