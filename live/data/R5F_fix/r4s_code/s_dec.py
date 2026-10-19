"""Stage 2 of the set-2a candidate (agent R3S): outer decode of the recovered shots of s_post.py with the production BB
machinery (post/bbpass.py BBPass.decode_sector: BP+OSD seed, slice decoder class sums, ILP fallback, skip at 30 nats).

X sector: production decode of each recovered shot (no extras).
Z sector: R2K's exact marginalization over the dephasing extras.  Variant v (relative weight x_v, detector rows
nodes_v, observable flip o_v) is decoded as the syndrome s + e(nodes_v), and the class log sums combine as
    Z_c = logsumexp(Z_0[c], log x_v + Z_v[c xor o_v]).
Speed (new here):
  * every variant is first scored with the production BP+OSD decoder: b_v = w_bp(v) - log x_v (an upper bound on the
    variant's lightest configuration).  A variant whose b_v exceeds the shot's best b by more than DELTA nats is
    dropped: its contribution to either class is below exp(-DELTA) of the best variant's (up to the degeneracy of
    its lightest class), far below every cut we use;
  * shots whose X-sector minimum weight exceeds the light-shot limit, or whose best Z bound exceeds SKIP nats, are
    rejected by the light-shot rule whatever the exact Z decode gives, so their Z variants are not decoded exactly;
  * the exact decodes go through one syndrome cache for the whole chunk (variants of different shots repeat).
Score: est = 0.75 min(pwX, .5) + min(pwZ, .5) + est_cat; light-shot weight of Z = min_v (W_v - log x_v).

    python s_dec.py <pir> <shots.jsonl[.gz]> <n_total> <q> <post.pkl> <out.npz> <tables_dir> [--delta 25] [--batch 200]
"""
import math, os, sys, time, pickle
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); import r4env  # noqa: E402,F401  (protosim tree on the cloud or the laptop)
sys.path.insert(0, HERE)
import mtables  # noqa: E402,F401
from post.bbpass import BBPass  # noqa: E402
from post.decoders import fidelity  # noqa: E402
from shots import load_rows, load_rows_sel  # noqa: E402


def lse(a, b):
    m = max(a, b)
    if m == -math.inf:
        return -math.inf
    return m + math.log(math.exp(a - m) + math.exp(b - m))


def summ(Z):
    zmax = np.maximum(Z[:, 0], Z[:, 1])
    zmin = np.minimum(Z[:, 0], Z[:, 1])
    with np.errstate(invalid='ignore', over='ignore'):
        pw = np.exp(zmin - zmax) / (1 + np.exp(zmin - zmax))
    pw = np.where(np.isfinite(pw), pw, 0.5)
    return (Z[:, 1] > Z[:, 0]).astype(np.uint8), pw


class Exact:
    """production decode (post/bbpass.py decode_sector logic) of single syndromes with one cache.  refine=False skips
    the integer-programming refinement (used for the non-leading variants of a shot)."""
    def __init__(self, P, s, skip_w=30.0):
        self.P, self.s, self.skip_w = P, s, skip_w
        self.cache = {}
        self.n = 0
        self.hit = 0
        self.nilp = 0
        self.k_light = int(os.environ.get('R3S_KLIGHT', 2))

    def __call__(self, syn, refine=True):
        key = syn.tobytes()
        r = self.cache.get(key)
        if r is not None and (r[2] or not refine):
            self.hit += 1
            return r[0], r[1]
        P, s, skip_w = self.P, self.s, self.skip_w
        d = P.A.dec[s]
        sd = P.sd[s]
        e = P.bp[s].decode(syn)
        x0 = np.flatnonzero(e)
        w0 = float(d.w[x0].sum())
        c0 = int(d.L[x0].sum() % 2)
        done = False
        if not d.check(syn, x0, c0):
            w, z = P._two_runs(sd, syn, None, P._seed(s, syn, None) if refine else ())
            if min(w) > skip_w or not refine:
                done = True
            else:
                w0, x0, c0 = d.best_any(syn)
                self.nilp += 1
        if not done:
            x1 = P._seed(s, syn, c0) if refine else ()       # non-leading variants: one slice run, no seed run
            k_old = sd.k
            if not refine:
                sd.k = self.k_light
            try:
                w, z = P._two_runs(sd, syn, x0, x1)
            finally:
                sd.k = k_old
            if min(w) <= skip_w and refine and (w[c0] < w0 - 1e-6 or w[1 - c0] < w0 - 1e-6):
                w0, x0, c0 = d.best_any(syn)
                self.nilp += 1
                x1 = P._seed(s, syn, c0)
                w, z = P._two_runs(sd, syn, x0, x1)
        r = (np.array(w, float).copy(), np.array(z, float).copy(), refine)
        self.cache[key] = r
        self.n += 1
        return r[0], r[1]


def main():
    a = sys.argv[1:]
    pir, shots_file, n_total, q, fpost, out, tdir = a[0], a[1], int(a[2]), float(a[3]), a[4], a[5], a[6]
    DELTA = float(a[a.index('--delta') + 1]) if '--delta' in a else 16.0
    ECAP = float(a[a.index('--ecap') + 1]) if '--ecap' in a else 1e-2       # recovered shots need total est < ECAP
    NMAX = int(a[a.index('--nattempt') + 1]) if '--nattempt' in a else 0     # only attempts s < NMAX
    BS = int(a[a.index('--batch') + 1]) if '--batch' in a else 200
    WL = 20.0          # light-shot rule of production
    SKIP = 30.0        # production skip_w
    t0 = time.time()
    post = pickle.load(open(fpost, 'rb'))
    res, rec, infos = post['res'], post['rec'], post['infos']
    P = BBPass(pir, lam_q=q, verbose=False, table_dir=tdir)
    A = P.A
    sdz = P.sd['Z']
    if os.environ.get('R3S_ZMEM', '0') == '1':
        sdz.S = [np.array(x) for x in sdz.S]          # Z tables in memory (0.2 GB), X tables stay memory-mapped
        sdz.M = [np.array(x) for x in sdz.M]
    print('init %.0fs' % (time.time() - t0), flush=True)
    ec_all = np.array([infos[int(i)]['est_cat'] for i in rec])
    sel = ec_all < ECAP
    if NMAX:
        sel &= res['s'][rec] < NMAX
    AMIN = int(a[a.index('--amin') + 1]) if '--amin' in a else 0           # only attempts s >= AMIN
    if AMIN:
        sel &= res['s'][rec] >= AMIN
    rec = rec[sel]
    ec_sel = ec_all[sel]
    rec = rec[np.argsort(ec_sel, kind='stable')]      # lowest est_cat first: a truncated run is exact below its cut
    TMAX = float(a[a.index('--tmax') + 1]) if '--tmax' in a else 1e18
    n = len(rec)
    print('recovered shots to decode: %d (est_cat < %.0e%s)' % (n, ECAP, (', attempts < %d' % NMAX) if NMAX else ''), flush=True)
    rr = load_rows_sel(shots_file, A.ndet, len(A.outer['data_ids']), rec)     # only the rows decoded here
    assert rr['n_rows'] == res['n_rows']
    pos = np.searchsorted(rr['row'], rec)
    assert np.array_equal(rr['row'][pos], rec)
    r = dict(fx=rr['fx'][pos], fz=rr['fz'][pos], psi=rr['psi'][pos])
    Dr = rr['D'][pos]
    del rr
    sX = A.syndromes('X', Dr)[:, A.dec['X'].keep]
    sZ = A.syndromes('Z', Dr)[:, A.dec['Z'].keep]
    dZ = A.dec['Z']
    exZ = Exact(P, 'Z', SKIP)
    bpc = {}
    WX = np.zeros((n, 2)); ZX = np.zeros((n, 2))
    Zc = np.full((n, 2), -math.inf); Wmin = np.full((n, 2), math.inf)
    Z0 = np.full((n, 2), -math.inf)
    nvar = np.zeros(n, np.int64); nkept = np.zeros(n, np.int64); zdone = np.zeros(n, bool)
    bbest = np.full(n, math.inf)
    t_bp = t_ex = t_x = 0.0
    n_done = 0
    NPROC = int(a[a.index('--nproc') + 1]) if '--nproc' in a else 0      # worker mode: parts with index % NPROC == RANK
    RANK = int(a[a.index('--rank') + 1]) if '--rank' in a else 0
    starts = list(range(0, n, BS))
    if '--reverse' in a:                 # helper worker: parts from the end, skipping parts that exist
        starts = starts[::-1]
    for b0 in starts:
        if time.time() - t0 > TMAX:
            break
        b1 = min(n, b0 + BS)
        part = '%s.part%04d.npz' % (out, b0 // BS)
        if NPROC:
            if ('--reverse' not in a and (b0 // BS) % NPROC != RANK) or os.path.exists(part):
                continue
        else:
            n_done = b1
        if os.path.exists(part):
            z = np.load(part)
            for k_ in ('WX', 'ZX', 'Zc', 'Wmin', 'Z0', 'nvar', 'nkept', 'zdone', 'bbest'):
                locals()[k_][b0:b1] = z[k_]
            continue
        ta = time.time()
        wx, zx = P.decode_sector('X', sX[b0:b1], check=0.0, rng=None, skip_w=SKIP)
        WX[b0:b1] = wx; ZX[b0:b1] = zx
        t_x += time.time() - ta
        for k in range(b0, b1):
            i = int(rec[k])
            vs = [(sZ[k], 0.0, 0)]
            for nodes, tl, wlog, x in infos[i]['extras']:
                s2 = sZ[k].copy()
                if len(nodes):
                    s2[np.asarray(nodes, np.int64)] ^= 1
                vs.append((s2, math.log(max(x, 1e-300)), (int(tl) >> 1) & 1))
            nvar[k] = len(vs)
            tb = time.time()
            bnd = np.empty(len(vs))
            for v, (s2, lx, o) in enumerate(vs):
                kb = s2.tobytes()
                wb = bpc.get(kb)
                if wb is None:
                    e = P.bp['Z'].decode(s2)
                    x0 = np.flatnonzero(e)
                    wb = float(dZ.w[x0].sum()) if dZ.check(s2, x0, int(dZ.L[x0].sum() % 2)) else 1e9
                    if len(bpc) < 2000000:
                        bpc[kb] = wb
                bnd[v] = wb - lx
            t_bp += time.time() - tb
            bbest[k] = bnd.min()
            if WX[k].min() > WL or bnd.min() > SKIP:
                continue            # rejected by the light-shot rule whatever the exact Z decode gives
            zx = ZX[k]
            pwx = 1.0 / (1.0 + math.exp(min(700.0, abs(zx[0] - zx[1]))))
            if 0.75 * min(pwx, .5) + infos[int(rec[k])]['est_cat'] >= ECAP:
                continue            # total est >= ECAP whatever the Z decode gives
            tc = time.time()
            keep = np.flatnonzero(bnd <= bnd.min() + DELTA)
            lead = int(np.argmin(bnd))
            nkept[k] = len(keep)
            for v in keep:
                s2, lx, o = vs[v]
                w, z = exZ(s2, refine=(v == lead))
                if v == 0:
                    Z0[k] = z
                for c in (0, 1):
                    Zc[k, c] = lse(Zc[k, c], lx + z[c ^ o])
                    Wmin[k, c] = min(Wmin[k, c], w[c ^ o] - lx)
            zdone[k] = True
            t_ex += time.time() - tc
        np.savez(part + '.tmp.npz', WX=WX[b0:b1], ZX=ZX[b0:b1], Zc=Zc[b0:b1], Wmin=Wmin[b0:b1], Z0=Z0[b0:b1],
                 nvar=nvar[b0:b1], nkept=nkept[b0:b1], zdone=zdone[b0:b1], bbest=bbest[b0:b1])
        os.replace(part + '.tmp.npz', part)
        print('  %d of %d shots: X %.0fs, BP bounds %.0fs, exact Z %.0fs (%d decodes, %d cache hits)' % (
            b1, n, t_x, t_bp, t_ex, exZ.n, exZ.hit), flush=True)
    if NPROC:
        print('worker %d of %d done (%.0fs)' % (RANK, NPROC, time.time() - t0), flush=True)
        return
    ecut = float(infos[int(rec[n_done])]['est_cat']) if n_done < n else ECAP
    rec = rec[:n_done]; n = n_done
    WX, ZX, Zc, Wmin, Z0 = WX[:n], ZX[:n], Zc[:n], Wmin[:n], Z0[:n]
    nvar, nkept, zdone, bbest = nvar[:n], nkept[:n], zdone[:n], bbest[:n]
    print('decoded %d of %d recovered shots in est_cat order: results exact for cuts below %.3g' % (n, len(sel.nonzero()[0]), ecut), flush=True)
    pX, pwX = summ(ZX)
    pZ, pwZ = summ(np.where(np.isfinite(Zc), Zc, 0.0))
    pZ0, pwZ0 = summ(np.where(np.isfinite(Z0), Z0, 0.0))
    a_ = (r['fx'][:n][:, A.zbar_pos].sum(axis=1) % 2) ^ pX
    b_ = (r['fz'][:n][:, A.xbar_pos].sum(axis=1) % 2) ^ pZ
    F = fidelity(r['psi'][:n], a_, b_)
    b0_ = (r['fz'][:n][:, A.xbar_pos].sum(axis=1) % 2) ^ pZ0
    F0 = fidelity(r['psi'][:n], a_, b0_)
    est_cat = np.array([infos[int(i)]['est_cat'] for i in rec])
    light = zdone & (WX.min(axis=1) <= WL) & (Wmin.min(axis=1) <= WL)
    est = 0.75 * np.minimum(pwX, .5) + np.minimum(pwZ, .5) + est_cat
    est = np.where(light & (est < ECAP), est, np.inf)
    out_d = dict(res)
    out_d.pop('mu', None)
    out_d.update(n_total=n_total, idx_rec=rec, pwX=pwX, pwZ=pwZ, pwZ0=pwZ0, wX=WX, wZ=Wmin, zX=ZX, zZ=Zc, F=F,
                 F_noextras=F0, est_cat=est_cat, p_fatal=np.array([infos[int(i)]['p_fatal'] for i in rec]),
                 nvar=nvar, nkept=nkept, zdone=zdone, bbest=bbest, light=light, est=est, delta=DELTA, ecap=ECAP,
                 nmax=NMAX, n_rec_all=int(len(ec_all)), n_ilp=exZ.nilp, ecut=ecut)
    np.savez(out, **out_d)
    bad = F < 1 - 1e-6
    print('decoded %d recovered shots (%d light, %d with est < %.0e), %d Z variants, %d kept, %d exact decodes (%d ILP); '
          'X %.0fs BP %.0fs exact %.0fs' % (n, light.sum(), np.isfinite(est).sum(), ECAP, nvar.sum(), nkept.sum(), exZ.n,
                                             exZ.nilp, t_x, t_bp, t_ex), flush=True)
    print('failures among light %d (without extras %d); by est:' % ((bad & light).sum(), ((F0 < 1 - 1e-6) & light).sum()), end='')
    for t in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1):
        s_ = est <= t
        print('  <=%.0e: %d/%d' % (t, bad[s_].sum(), s_.sum()), end='')
    print(flush=True)
    import glob as _g
    for f in _g.glob(out + '.part*.npz'):
        os.remove(f)
    print('total %.0fs' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
