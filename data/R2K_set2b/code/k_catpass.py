"""Probabilistic catalyst acceptance for set 2b (BB pass, s2k), agent R2K: port of agent C's candidate decoder
(C_catrule/code/candidate.py + catpost.py) to the BB pass decoder post/bbpass.py.

Production acceptance is unchanged.  Shots that the catalyst rule (TL2 on the catalyst series, plus a zero final
catalyst syndrome) rejects, but that pass every post-selected detector, are scored by C's catalyst posterior
(CatPosterior: one late persistent catalyst error with masked or residual deviations, its creation time, the final
readout's consistency, lambda after the correction).  A shot is recovered when the posterior reads lambda = 1 and
est_cat < cap.  Its outer code is decoded by the production BBPass machinery:
  X sector: the production decode (BP+OSD seed, slice decoder, ILP fallback, skip at 30 nats).
  Z sector: C's dephasing extras (Z on the CC controls of the error's segments, each segment flipped with prob. 1/2)
            enter by exact marginalization: every extra outcome v (relative weight x_v, mirror detectors nodes_v,
            observable flip o_v) is decoded as its own syndrome s + e(nodes_v), and the class log sums combine as
            Z_c = logsumexp(0 + Z_0[c], log x_v + Z_v[c xor o_v]).
Score as production plus the catalyst term: est = 0.75 min(pwX, .5) + min(pwZ, .5) + est_cat; light-shot weight
min over the outcomes of (W_v - log x_v).

    python k_catpass.py <pir> <shots.jsonl[.gz]> <n_total> <lam_q> <out.npz> [--cap 0.01] [--limit N] [--tables DIR]
"""
import json, math, os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
for _p in (os.environ.get('PROTOSIM'), '@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim', os.getcwd()):
    if _p and os.path.isdir(os.path.join(_p, 'post')):
        PROTO = _p
        break
sys.path.insert(0, PROTO)
sys.path.insert(0, HERE)

import ktables  # noqa: E402,F401  (mmap .npy tables)
from post.softbb import SoftBB  # noqa: E402
from post.bbpass import BBPass  # noqa: E402
from post.decoders import fidelity  # noqa: E402
from shots import load_rows  # noqa: E402
from catpost import CatPosterior  # noqa: E402


class LGShim:
    """the attributes Persistent reads from a lifted-graph decoder: detector ids of the decoder rows, lambda id"""
    def __init__(self, hg):
        self.regs = np.asarray(hg.keep, dtype=np.int64)
        self.lam = None


def lse(a, b):
    m = max(a, b)
    if m == -math.inf:
        return -math.inf
    return m + math.log(math.exp(a - m) + math.exp(b - m))


def main():
    a = sys.argv[1:]
    pir, shots_file, n_total, q, out = a[0], a[1], int(a[2]), float(a[3]), a[4]
    cap = float(a[a.index('--cap') + 1]) if '--cap' in a else 0.01
    limit = int(a[a.index('--limit') + 1]) if '--limit' in a else 0
    tdir = a[a.index('--tables') + 1] if '--tables' in a else None
    skip_w = 30.0
    t0 = time.time()
    import pickle, gc
    fpost = out + '.post.pkl'
    if os.path.exists(fpost):
        # stage 2: the posterior of stage 1, then the outer decode (two processes keep the peak memory low)
        post = pickle.load(open(fpost, 'rb'))
        P = BBPass(pir, lam_q=q, verbose=False, table_dir=tdir)
        A = P.A
        r = load_rows(shots_file, A.ndet, len(A.outer['data_ids']))
        D = r['D']
        decode(P, A, r, D, post, out, q, skip_w, t0)
        return
    A = SoftBB(pir, lam_soft=q)
    lg = LGShim(A.dec['Z'])
    CP = CatPosterior(pir, lg, A.m['Z'], q, catfinal=A.catfinal, kappa_m=float(os.environ.get('KAPPA_M', 0.5)),
                      max_missing=int(os.environ.get('MAX_MISSING', 2)), max_resid=int(os.environ.get('MAX_RESID', 0)))
    t_init = time.time() - t0
    r = load_rows(shots_file, A.ndet, len(A.outer['data_ids']))
    D = r['D']
    S_all = D.shape[0]
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    psok = ~D[:, ps].any(axis=1)
    lam_raw, syn0 = A.catfinal.decode(r['fin'], correct=False)
    lam_raw = np.asarray(lam_raw); syn0 = np.asarray(syn0, dtype=bool)
    tl2 = A.cser.accept_matrix2(D)
    ok = psok & tl2 & syn0 & (lam_raw == 1)
    CP.fit(D[ok])
    # C's v3 pre-filter: skip shots with a persistent series (contiguous deviations to the last slot) whose first
    # deviation's check interval starts before the last qutrit's first gate-2 CC layer (fatal or ambiguous)
    early = np.zeros(S_all, dtype=bool)
    g2 = max(CP.g2_first.values())
    for key, ds in A.cser.series.items():
        M = D[:, ds]
        cnt = M.sum(axis=1)
        fdev = np.argmax(M, axis=1)
        L = len(ds)
        contig = (cnt == (L - fdev)) & (cnt >= 2)
        tk = np.array(CP.slot_ticks[key])
        prev = np.where(fdev > 0, tk[np.maximum(fdev - 1, 0)], -1)
        early |= contig & (prev < g2)
    cand = np.flatnonzero(psok & ~(tl2 & syn0) & ~early & ~(syn0 & (lam_raw != 1)))
    if limit:
        cand = cand[:limit]
    t1 = time.time()
    infos = {}
    nlam = nnone = ncap = 0
    for i in cand:
        inf = CP.explain2(D[i], r['fin'][i], bool(syn0[i]), int(lam_raw[i]))
        if inf is None:
            nnone += 1
            continue
        if inf['lam'] != 1:
            nlam += 1
            continue
        if inf['est_cat'] >= cap:
            ncap += 1
            continue
        infos[int(i)] = inf
    rec = np.array(sorted(infos), dtype=np.int64)
    t_post = time.time() - t1
    print('init %.0fs; rows %d, production ok %d, catalyst-rejected candidates %d (early skipped %d); recovered %d '
          '(no explanation %d, lambda!=1 %d, est_cat>=cap %d) in %.0fs' % (
              t_init, S_all, ok.sum(), len(cand), int((psok & ~(tl2 & syn0) & early).sum()), len(rec), nnone, nlam,
              ncap, t_post), flush=True)
    res = dict(n_rows=S_all, n_ok=int(ok.sum()), n_total=n_total, idx_ok=np.flatnonzero(ok), s=r['s'],
               n_cand=len(cand), n_early=int((psok & ~(tl2 & syn0) & early).sum()), cap=cap, q=q)
    post = dict(res=res, rec=rec, infos={int(i): dict(est_cat=v['est_cat'], p_fatal=v['p_fatal'], p_lw=v['p_lw'],
                                                       meas=v.get('meas', 0.0), extras=[(np.asarray(n_, np.int64), int(tl), float(wl), float(x))
                                                                                         for n_, tl, wl, x in v['extras']])
                                         for i, v in infos.items()},
                syn0=syn0, tl2=tl2, lam_raw=lam_raw)
    pickle.dump(post, open(fpost + '.tmp', 'wb')); os.replace(fpost + '.tmp', fpost)
    print('posterior saved; outer decode in a fresh process image', flush=True)
    sys.stdout.flush(); sys.stderr.flush()
    if os.name == 'nt':        # Windows has no exec: run the decode stage as a child and wait for it
        import subprocess
        del CP, A, r, D
        gc.collect()
        rc = subprocess.run([sys.executable, '-u', os.path.abspath(__file__)] + sys.argv[1:]).returncode
        sys.exit(rc)
    os.execv(sys.executable, [sys.executable, '-u', os.path.abspath(__file__)] + sys.argv[1:])


def decode(P, A, r, D, post, out, q, skip_w, t0):
    import pickle
    res = post['res']; rec = post['rec']; infos = post['infos']; syn0 = post['syn0']; tl2 = post['tl2']
    lam_raw = post['lam_raw']
    if len(rec):
        t2 = time.time()
        Dr = D[rec]
        sX = A.syndromes('X', Dr)[:, A.dec['X'].keep]
        sZ = A.syndromes('Z', Dr)[:, A.dec['Z'].keep]
        nd = sZ.shape[1]
        # variants: (shot index, syndrome, log weight, obs flip)
        var_rows = []; var_of = []; v0 = []
        for k, i in enumerate(rec):
            v0.append(len(var_rows))
            var_rows.append(sZ[k]); var_of.append((k, 0.0, 0))
            for nodes, tl, wlog, x in infos[int(i)]['extras']:
                s2 = sZ[k].copy()
                nodes = np.asarray(nodes, dtype=np.int64)
                if len(nodes):
                    s2[nodes] ^= 1
                var_rows.append(s2); var_of.append((k, math.log(max(x, 1e-300)), (int(tl) >> 1) & 1))
        VZ = np.array(var_rows, dtype=np.uint8).reshape(-1, nd)
        n = len(rec); nv = len(var_rows)
        # decode in batches of shots with checkpoint files (resumable after a kill)
        WX = np.zeros((n, 2)); ZX = np.zeros((n, 2)); WV = np.zeros((nv, 2)); ZV = np.zeros((nv, 2))
        vb = list(v0) + [nv]
        BS = int(os.environ.get('KCAT_BATCH', 40))
        for b0 in range(0, n, BS):
            b1 = min(n, b0 + BS)
            part = '%s.part%04d.npz' % (out, b0 // BS)
            if os.path.exists(part):
                z = np.load(part)
                if z['b0'] == b0 and z['b1'] == b1:
                    WX[b0:b1] = z['WX']; ZX[b0:b1] = z['ZX']; WV[vb[b0]:vb[b1]] = z['WV']; ZV[vb[b0]:vb[b1]] = z['ZV']
                    continue
            wx, zx = P.decode_sector('X', sX[b0:b1], check=0.0, rng=None, skip_w=skip_w)
            wv, zv = P.decode_sector('Z', VZ[vb[b0]:vb[b1]], check=0.0, rng=None, skip_w=skip_w)
            WX[b0:b1] = wx; ZX[b0:b1] = zx; WV[vb[b0]:vb[b1]] = wv; ZV[vb[b0]:vb[b1]] = zv
            np.savez(part + '.tmp.npz', b0=b0, b1=b1, WX=wx, ZX=zx, WV=wv, ZV=zv)
            os.replace(part + '.tmp.npz', part)
        Zc = np.full((n, 2), -math.inf); Wmin = np.full((n, 2), math.inf); nvar = np.zeros(n, np.int64)
        for v, (k, lx, o) in enumerate(var_of):
            nvar[k] += 1
            for c in (0, 1):
                Zc[k, c] = lse(Zc[k, c], lx + ZV[v, c ^ o])
                Wmin[k, c] = min(Wmin[k, c], WV[v, c ^ o] - lx)
        def summ(Z):
            zmax = np.maximum(Z[:, 0], Z[:, 1]); zmin = np.minimum(Z[:, 0], Z[:, 1])
            with np.errstate(invalid='ignore', over='ignore'):
                pw = np.exp(zmin - zmax) / (1 + np.exp(zmin - zmax))
            pw = np.where(np.isfinite(pw), pw, 0.5)
            return (Z[:, 1] > Z[:, 0]).astype(np.uint8), pw
        pX, pwX = summ(ZX)
        pZ, pwZ = summ(Zc)
        # the no-extras Z decode (variant 0 of each shot), for the record
        pZ0, pwZ0 = summ(ZV[np.array(v0, dtype=np.int64)])
        a_ = (r['fx'][rec][:, A.zbar_pos].sum(axis=1) % 2) ^ pX
        b_ = (r['fz'][rec][:, A.xbar_pos].sum(axis=1) % 2) ^ pZ
        F = fidelity(r['psi'][rec], a_, b_)
        b0 = (r['fz'][rec][:, A.xbar_pos].sum(axis=1) % 2) ^ pZ0
        F0 = fidelity(r['psi'][rec], a_, b0)
        est_cat = np.array([infos[int(i)]['est_cat'] for i in rec])
        res.update(idx_rec=rec, pwX=pwX, pwZ=pwZ, pwZ0=pwZ0, wX=WX, wZ=Wmin, F=F, F_noextras=F0, est_cat=est_cat,
                   p_fatal=np.array([infos[int(i)]['p_fatal'] for i in rec]),
                   p_lw=np.array([infos[int(i)]['p_lw'] for i in rec]),
                   p_meas=np.array([infos[int(i)].get('meas', 0.0) for i in rec]),
                   nvar=nvar, syn0=syn0[rec], tl2=tl2[rec], lam_raw=lam_raw[rec])
        est = 0.75 * np.minimum(pwX, .5) + np.minimum(pwZ, .5) + est_cat
        light = (WX.min(axis=1) <= 20) & (Wmin.min(axis=1) <= 20)
        bad = F < 1 - 1e-6
        print('decoded %d recovered shots, %d Z variants (%.0fs); light %d; failures %d (no extras %d); by est (light): '
              % (n, len(var_of), time.time() - t2, light.sum(), bad.sum(), (F0 < 1 - 1e-6).sum()), end='')
        for t in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2):
            s_ = (est <= t) & light
            print('<=%.0e: %d/%d  ' % (t, bad[s_].sum(), s_.sum()), end='')
        print(flush=True)
    res['t_total'] = time.time() - t0
    np.savez(out, **res)
    import glob as _g
    for f in _g.glob(out + '.part*.npz'):
        os.remove(f)
    if os.path.exists(out + '.post.pkl'):
        os.remove(out + '.post.pkl')
    print('total %.0fs' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
