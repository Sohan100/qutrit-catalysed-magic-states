"""Case-control studies on the shared shots: forced logical gap and the Tesseract audit.

  python casecontrol.py select STEM [--nrand 2000] [--decs relay,relay1,bposd,bplsd,gari]
      S = every shot that any listed decoder failed (any observable) on the blocks all of them finished,
      plus a uniform random sample R of nrand shots from those blocks.  Writes cc/STEM.sel.npz.
  python casecontrol.py gap STEM
      Forced logical-0 gap.  We append the observable-0 row L0 of the DEM to H as an extra check and decode
      every shot of S twice with the extra syndrome bit set to 0 and to 1, once with Relay-BP-5 and once with
      BP-OSD-CS10 on the augmented matrix.  W*(t) is the lightest valid solution found with L0.e = t.
      Writes cc/STEM.gap.npz.
  python casecontrol.py tess STEM [--max N] [--forced]
      Tesseract short beam on the shots of S (failures first, then R), with per-shot cost and low-confidence
      flag.  --forced also decodes both logical-0 classes with an extra detector for L0 (Tesseract forced gap).
      Writes cc/STEM.tess.npz (partial results are saved every 25 shots).
"""
import sys
sys.dont_write_bytecode = True
import os
import time
import numpy as np
import scipy.sparse as sp

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import points  # noqa: E402
import decoders2  # noqa: E402
import analyze  # noqa: E402

D = points.D
CC = os.path.join(D, 'cc')


def arg(name, default):
    if name in sys.argv:
        return sys.argv[sys.argv.index(name) + 1]
    return default


def select(stem, nrand, decs):
    data = {d: analyze.load(stem, d) for d in decs}
    data = {d: v for d, v in data.items() if v}
    common = sorted(set.intersection(*[set(v) for v in data.values()]))
    q = points.parse_stem(stem)
    bs = 10000 if q['n'] == 72 else 2000
    fails = np.zeros(len(common) * bs, dtype=bool)
    for d, v in data.items():
        fails |= analyze.cat(v, 'fail_block', common)
    rng = np.random.default_rng(12345)
    N = len(fails)
    R = np.zeros(N, dtype=bool)
    R[rng.choice(N, min(nrand, N), replace=False)] = True
    sel = np.flatnonzero(fails | R)
    blk = np.array(common)[sel // bs]
    idx = sel % bs
    os.makedirs(CC, exist_ok=True)
    np.savez(os.path.join(CC, stem + '.sel.npz'), blocks=np.array(common), pos=sel, block=blk, idx=idx,
             inU=fails[sel], inR=R[sel], N=N, nR=int(R.sum()), decs=np.array(list(data)), bs=bs)
    print(stem, 'common blocks', len(common), 'N', N, 'union failures', int(fails.sum()), 'selected', len(sel))


def load_sel_shots(stem, dem):
    z = np.load(os.path.join(CC, stem + '.sel.npz'))
    syn_all, dets_all, obs_all = [], [], []
    cache = {}
    for b, i in zip(z['block'], z['idx']):
        if b not in cache:
            cache.clear()
            cache[b] = points.load_block(stem, int(b), dem)
        dets, syn, obs = cache[b]
        dets_all.append(dets[i])
        syn_all.append(syn[i])
        obs_all.append(obs[i])
    return z, np.array(dets_all), np.array(syn_all), np.array(obs_all)


def gap(stem, use_relay):
    """Forced decoders: 0 Tesseract short beam on the DEM with an extra detector for L0, 1 BP-OSD-CS10 on
    [H; L0], 2 (optional, slow when it does not converge) Relay-BP-5 on [H; L0]."""
    from ldpc import BpOsdDecoder
    dem = points.DEM(stem)
    z, dets, syn, obs = load_sel_shots(stem, dem)
    n = points.parse_stem(stem)['n']
    Ha = sp.vstack([dem.H, sp.csr_matrix(dem.L[0:1])]).tocsc().astype(np.uint8)
    td = decoders2.TessDec(dem, stem, 'short')
    tessF = decoders2.TessDec(dem, stem, 'short', sdem=forced_dem(td.sdem))
    osdF = BpOsdDecoder(Ha, error_channel=list(dem.priors), max_iter=200, bp_method='minimum_sum',
                        ms_scaling_factor=1.0, osd_method='osd_cs', osd_order=10, schedule='parallel')
    relayF = None
    if use_relay:
        import relay_bp
        rl = decoders2.RelayDec(dem, n)
        relayF = relay_bp.RelayDecoderF32(sp.csr_matrix(Ha), error_priors=dem.priors, **rl.settings)
    S = len(syn)
    W = np.full((S, 2, 3), np.inf)        # shot, target t, forced decoder
    conv = np.zeros((S, 2, 3), dtype=bool)
    cpu = np.zeros((S, 2, 3))
    t0 = time.time()
    for s in range(S):
        for t in (0, 1):
            sa = np.append(syn[s], np.uint8(t)).astype(np.uint8)
            for j in range(3):
                c0 = time.thread_time()
                if j == 0:
                    e = tessF.decode_err(sa)[0]
                elif j == 1:
                    e = np.asarray(osdF.decode(sa), dtype=np.uint8)
                else:
                    if relayF is None:
                        continue
                    e = np.asarray(relayF.decode_detailed(sa).decoding, dtype=np.uint8)
                cpu[s, t, j] = time.thread_time() - c0
                if e is None:
                    continue
                ok = np.array_equal((Ha @ e.astype(np.int64)) % 2, sa)
                conv[s, t, j] = ok
                if ok:
                    W[s, t, j] = float(e.astype(np.float64) @ dem.llr)
        if s % 200 == 0:
            print('gap', stem, s, S, '%.0fs' % (time.time() - t0), flush=True)
    np.savez(os.path.join(CC, stem + '.gap.npz'), W=W, conv=conv, cpu=cpu, pos=z['pos'])
    print('done gap', stem, 'valid frac tess/osd/relay', conv[:, :, 0].mean(), conv[:, :, 1].mean(),
          conv[:, :, 2].mean(), 'cpu per forced decode', cpu.sum(axis=(0, 1)) / (2 * S))


def forced_dem(sdem):
    """Copy of the DEM with one extra detector that every error flipping L0 also flips."""
    import stim
    new = stim.DetectorErrorModel()
    nd = sdem.num_detectors
    for inst in sdem.flattened():
        if inst.type == 'error':
            tg = inst.targets_copy()
            if any(t.is_logical_observable_id() and t.val == 0 for t in tg):
                tg = tg + [stim.target_relative_detector_id(nd)]
            new.append('error', inst.args_copy(), tg)
        else:
            new.append(inst)
    return new


def tess(stem, nmax, forced):
    dem = points.DEM(stem)
    z, dets, syn, obs = load_sel_shots(stem, dem)
    order = np.concatenate([np.flatnonzero(z['inU']), np.flatnonzero(~z['inU'])])[:nmax]
    td = decoders2.TessDec(dem, stem, 'short')
    if forced:
        tf = decoders2.TessDec(dem, stem, 'short', sdem=forced_dem(td.sdem))
    out = dict(pos=z['pos'][order], ord=order)
    S = len(order)
    pred = np.zeros((S, dem.k), dtype=np.uint8)
    cost = np.full(S, np.nan)
    low = np.zeros(S, dtype=bool)
    cpu = np.zeros(S)
    fc = np.full((S, 2), np.nan)
    flow = np.zeros((S, 2), dtype=bool)
    fobs0 = np.zeros((S, 2), dtype=np.int8)
    path = os.path.join(CC, stem + ('.tessF.npz' if forced else '.tess.npz'))
    t0 = time.time()
    done = 0
    for a, s in enumerate(order):
        c0 = time.thread_time()
        o = td.decode(syn[s])
        cpu[a] = time.thread_time() - c0
        pred[a], cost[a], low[a] = o['obs'], o['cost'], not o['conv']
        if forced:
            for t in (0, 1):
                of = tf.decode(np.append(syn[s], np.uint8(t)))
                fc[a, t], flow[a, t], fobs0[a, t] = of['cost'], not of['conv'], of['obs'][0]
        done = a + 1
        if done % 25 == 0 or done == S:
            np.savez(path, pred=pred[:done], cost=cost[:done], low=low[:done], cpu=cpu[:done],
                     fcost=fc[:done], flow=flow[:done], fobs0=fobs0[:done], fail_block=(pred[:done] != obs[order[:done]]).any(1),
                     fail0=pred[:done, 0] != obs[order[:done], 0], **{k: v[:done] for k, v in out.items()})
            print('tess', stem, done, S, 'fails', int((pred[:done] != obs[order[:done]]).any(1).sum()),
                  '%.0fs' % (time.time() - t0), flush=True)


def ref(stem, decname, nmax):
    """Decode the shots of S (failures first, then the random sample) with any decoder of decoders2, typically
    a joint-DEM reference (tess_full, relay_xyz).  Writes cc/STEM.ref_DEC.npz, saved every 25 shots."""
    dem = points.DEM(stem)
    z, dets, syn, obs = load_sel_shots(stem, dem)
    order = np.concatenate([np.flatnonzero(z['inU']), np.flatnonzero(~z['inU'])])[:nmax]
    dec = decoders2.make(decname, dem, stem)
    S = len(order)
    pred = np.zeros((S, dem.k), dtype=np.uint8)
    cost = np.full(S, np.nan)
    conv = np.zeros(S, dtype=bool)
    cpu = np.zeros(S)
    path = os.path.join(CC, stem + '.ref_%s.npz' % decname)
    t0 = time.time()
    for a, s in enumerate(order):
        c0 = time.thread_time()
        o = dec.decode(syn[s], dets[s])
        cpu[a] = time.thread_time() - c0
        if 'err' in o:
            pred[a] = (dem.L.astype(np.int64) @ o['err'].astype(np.int64)) % 2
            cost[a] = float(o['err'].astype(np.float64) @ dem.llr)
        else:
            pred[a] = o['obs']
            cost[a] = o.get('cost', np.nan)
        conv[a] = o['conv']
        done = a + 1
        if done % 25 == 0 or done == S:
            fb = (pred[:done] != obs[order[:done]]).any(1)
            np.savez(path, pred=pred[:done], cost=cost[:done], conv=conv[:done], cpu=cpu[:done], fail_block=fb,
                     fail0=pred[:done, 0] != obs[order[:done], 0], pos=z['pos'][order[:done]], ord=order[:done])
            print('ref', decname, stem, done, S, 'fails', int(fb.sum()), '%.0fs' % (time.time() - t0), flush=True)


class Ilp:
    """Exact minimum-weight solution of H x = t (mod 2), x binary, by HiGHS (highspy) with integer slacks,
    adapted from studies/BB/soft2/code/decoders.py (_Ilp).  Warm-started from a feasible BP-OSD solution."""

    def __init__(self, H, w, time_limit=120.0):
        import highspy
        from scipy.sparse import hstack, identity
        A0 = H.tocsc().astype(float)
        self.A0 = A0.tocsr()
        nr, ne = A0.shape
        self.ne, self.nr, self.w = ne, nr, w
        A = hstack([A0, -2 * identity(nr, format='csc')]).tocsr()
        h = highspy.Highs()
        h.setOptionValue('output_flag', False)
        h.setOptionValue('mip_rel_gap', 0.0)
        h.setOptionValue('mip_abs_gap', 1e-7)
        h.setOptionValue('threads', 1)
        h.setOptionValue('time_limit', float(time_limit))
        rowdeg = np.asarray(A0.sum(axis=1)).ravel()
        nv = ne + nr
        h.addVars(nv, np.zeros(nv), np.concatenate([np.ones(ne), np.floor(rowdeg / 2.0) + 1]))
        h.changeColsCost(nv, np.arange(nv, dtype=np.int32), np.concatenate([w, np.zeros(nr)]))
        h.changeColsIntegrality(nv, np.arange(nv, dtype=np.int32),
                                np.array([highspy.HighsVarType.kInteger] * nv))
        z = np.zeros(nr)
        h.addRows(nr, z, z, A.nnz, A.indptr[:-1].astype(np.int32), A.indices.astype(np.int32),
                  A.data.astype(float))
        self.h, self.rows = h, np.arange(nr, dtype=np.int32)

    def __call__(self, target, hint=None):
        import highspy
        b = np.asarray(target, dtype=float)
        self.h.changeRowsBounds(len(b), self.rows, b, b)
        if hint is not None:
            hx = np.asarray(hint, dtype=float)
            ax = np.asarray(self.A0 @ hx).ravel()
            sol = highspy.HighsSolution()
            sol.col_value = list(np.concatenate([hx, (ax - b) / 2.0]))
            sol.value_valid = True
            self.h.setSolution(sol)
        self.h.run()
        st = self.h.modelStatusToString(self.h.getModelStatus())
        x = np.zeros(self.ne, dtype=np.uint8)
        sol = np.array(self.h.getSolution().col_value[:self.ne])
        if len(sol) == self.ne:
            x[sol > 0.5] = 1
        return x, st


def ilp(stem, nmax, time_limit):
    """Exact most-likely-error decoding (MLE) of the shots of S plus the exact logical-0 gap:
    one ILP on H (prediction for all observables) and one on [H; L0] forcing the other logical-0 class."""
    from ldpc import BpOsdDecoder
    dem = points.DEM(stem)
    z, dets, syn, obs = load_sel_shots(stem, dem)
    order = np.concatenate([np.flatnonzero(z['inU']), np.flatnonzero(~z['inU'])])[:nmax]
    Ha = sp.vstack([dem.H, sp.csr_matrix(dem.L[0:1])]).tocsc().astype(np.uint8)
    solver = Ilp(dem.H, dem.llr, time_limit)
    solverF = Ilp(Ha, dem.llr, time_limit)
    o = dict(max_iter=200, bp_method='minimum_sum', ms_scaling_factor=1.0, osd_method='osd_cs', osd_order=10)
    osd = BpOsdDecoder(dem.H, error_channel=list(dem.priors), **o)
    osdF = BpOsdDecoder(Ha, error_channel=list(dem.priors), **o)
    S = len(order)
    pred = np.zeros((S, dem.k), dtype=np.uint8)
    W = np.full(S, np.nan)
    WF = np.full(S, np.nan)
    st = np.zeros((S, 2), dtype='U24')
    cpu = np.zeros((S, 2))
    path = os.path.join(CC, stem + '.ilp.npz')
    t0 = time.time()
    for a, s in enumerate(order):
        c0 = time.thread_time()
        hint = np.asarray(osd.decode(syn[s]), dtype=np.uint8)
        x, st[a, 0] = solver(syn[s], hint)
        cpu[a, 0] = time.thread_time() - c0
        pred[a] = (dem.L.astype(np.int64) @ x.astype(np.int64)) % 2
        W[a] = float(x.astype(np.float64) @ dem.llr)
        sa = np.append(syn[s], np.uint8(1 - pred[a, 0])).astype(np.uint8)
        c0 = time.thread_time()
        hintF = np.asarray(osdF.decode(sa), dtype=np.uint8)
        okF = np.array_equal((Ha @ hintF.astype(np.int64)) % 2, sa)
        xF, st[a, 1] = solverF(sa, hintF if okF else None)
        cpu[a, 1] = time.thread_time() - c0
        WF[a] = float(xF.astype(np.float64) @ dem.llr)
        done = a + 1
        if done % 20 == 0 or done == S:
            fb = (pred[:done] != obs[order[:done]]).any(1)
            np.savez(path, pred=pred[:done], W=W[:done], WF=WF[:done], status=st[:done], cpu=cpu[:done],
                     fail_block=fb, fail0=pred[:done, 0] != obs[order[:done], 0], pos=z['pos'][order[:done]],
                     ord=order[:done])
            print('ilp', stem, done, S, 'fails', int(fb.sum()), 'nonopt', int((st[:done] != 'Optimal').sum()),
                  '%.0fs' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    cmd, stem = sys.argv[1], sys.argv[2]
    if cmd == 'select':
        select(stem, int(arg('--nrand', 2000)), arg('--decs', 'relay,relay1,bposd,bplsd,gari').split(','))
    elif cmd == 'gap':
        gap(stem, '--relay' in sys.argv)
    elif cmd == 'tess':
        tess(stem, int(arg('--max', 10 ** 9)), '--forced' in sys.argv)
    elif cmd == 'ref':
        ref(stem, sys.argv[3], int(arg('--max', 10 ** 9)))
    elif cmd == 'ilp':
        ilp(stem, int(arg('--max', 10 ** 9)), float(arg('--time-limit', 120)))
