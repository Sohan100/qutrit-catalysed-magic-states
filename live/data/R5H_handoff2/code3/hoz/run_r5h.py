"""Hand-off of one decoded set-2 pass chunk under the X rules K0 (label check) and K1 (one cat-row mechanism), with the
Z sector of Z2G, on the same hand-off shots (agent R5H, after run_r4h.py of agent R4H).

    python run_r5h.py <pir> <chunk_stem> <out.npz> <seed> <q> <tables_dir> [--window a0:a1] [--circ DIR] [--r R]
                      [--skipw 40] [--wz 30] [--limit N]

--r sets HANDOFF_R (default d_eff: 5 for s2k, 6 for s2qj).  The joint tables carry no r in their names, so every r needs
its own tables_dir.  <chunk_stem>.jsonl(.gz), .jsonl.bb6.npz and .engine.json as for run_r4h.py.
Per pass-OK shot (production tl2s rule):
  target  matching with crossing labels (hdecode); residual res = CAT xor labels (r-1 bits)
  X       joint decoder of agent B (pass + R_0 + source rounds + residual rows) with its lightest solution x0, on every
          shot whose residual has weight <= 2; ncat = number of x0 mechanisms that touch a residual row (krule.py)
  Z       joint Z decoder with x0 and gauge flips (agent R4H) on every shot whose X sector K0 or K1 can accept
          (residual zero, or x0 with ncat <= 1 and class(x0) = prediction), min wX <= wz
Outputs per shot the fields of run_r4h.py that summ_r5h.py needs, the residual, the X features and the fired hand-off
detectors (ragged) of the X-decoded shots, so other rules can be applied offline."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def main():
    a = sys.argv[1:]
    pir, stem, out, seed, q, tdir = a[0], a[1], a[2], int(a[3]), float(a[4]), a[5]
    limit = int(a[a.index('--limit') + 1]) if '--limit' in a else None
    skipw = float(a[a.index('--skipw') + 1]) if '--skipw' in a else 40.0
    wz = float(a[a.index('--wz') + 1]) if '--wz' in a else 30.0
    if '--r' in a:
        os.environ['HANDOFF_R'] = a[a.index('--r') + 1]
    if '--uc' in a:
        os.environ['HANDOFF_UC'] = '1'
    if os.path.exists(out):
        print('exists', out)
        return
    os.environ.setdefault('B_PROD_TABLES', tdir)
    os.environ.setdefault('B_TABLES', tdir)
    import numpy as np
    import hsim, jointdec, gauge_rule, krule
    from post.decoders import fidelity
    t0 = time.time()
    circ = a[a.index('--circ') + 1] if '--circ' in a else os.path.join(
        os.path.dirname(os.path.abspath(out)), 'circ_' + os.path.basename(out)[:-4])
    H = hsim.Handoff(pir, circ, verbose=False)
    shots = hsim.PassShotsBB(stem, limit=limit)
    if '--window' in a:
        a0, a1 = (int(x) for x in a[a.index('--window') + 1].split(':'))
        m = (shots.shot >= a0) & (shots.shot < a1)
        for k_ in ('idx', 'fx', 'fz', 'psi', 'shot', 'F', 'zX', 'zZ', 'wX', 'wZ', 'pwX', 'pwZ', 'predX', 'predZ', 'est'):
            setattr(shots, k_, getattr(shots, k_)[m])
        shots.det = [d_ for d_, keep in zip(shots.det, m) if keep]
        shots.n_total = a1 - a0
    t_load = time.time() - t0
    o = H.process(shots, seed, decode_all=True)
    t_sim = time.time() - t0 - t_load
    det, obs = o['det'], o['obs']
    S = len(shots.idx)
    G = gauge_rule.gauge_of_obs(obs)
    res_bits = (det[:, H.i_cat] ^ o['cat_lab']).astype(np.uint8)
    res = dict(idx=o['idx'], shot=o['shot'], est_pass0=shots.est, F_pass0=shots.F, ps_src=o['ps_src'],
               ps_cat=o['ps_cat'], cat_ok=o['cat_ok'], est_t=o['est_t'], gapX_t=o['gapX_t'], gapZ_t=o['gapZ_t'],
               dp_x=o['dp_x'].astype(np.uint8), dfin_x=o['dfin_x'].astype(np.uint8), G=G,
               obs=obs.astype(np.uint8), predX_t=o['predX_t'], predZ_t=o['predZ_t'],
               pwX_pass0=shots.pwX, pwZ_pass0=shots.pwZ, wX_pass0=shots.wX, wZ_pass0=shots.wZ,
               cat_res=res_bits, src_fire=det[:, H.i_src].sum(axis=1), dpz_w=o['dp_z'].sum(axis=1))
    # ---- joint model, both sectors
    t2 = time.time()
    J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
    ctm = krule.cat_touch_mask(J)
    t_jinit = time.time() - t2
    rw = res_bits.sum(axis=1)
    selX = np.flatnonzero(rw <= 2)
    pXs = np.zeros(S, np.uint8); jpwX = np.full(S, 0.5); jwX = np.full((S, 2), np.inf)
    xc0 = np.full(S, -1, np.int64); xw0 = np.full(S, np.inf); xncat = np.full(S, -1, np.int64)
    xcm = np.full((S, 2), -1, np.int64); xdec = np.zeros(S, bool)
    t3 = time.time()
    syn = None
    if len(selX):
        syn = J.syndromes([shots.det[i] for i in selX], det[selX], o['dp_z'][selX], o['dp_x'][selX],
                          o['cat_lab'][selX])
        W_, Z_, X0, C0, W0 = gauge_rule.decode_x0(J, syn['X'], 'X', skip_w=skipw)
        pr, pw = gauge_rule.summarize(W_, Z_)
        nc, cm = krule.x0_cat_features(J, X0, ctm)
        pXs[selX] = pr; jpwX[selX] = pw; jwX[selX] = W_; xc0[selX] = C0; xw0[selX] = W0
        xncat[selX] = nc; xcm[selX] = cm; xdec[selX] = True
    t4 = time.time()
    okx = (rw == 0) | ((xncat >= 0) & (xncat <= 1) & (xc0 >= 0) & (xc0 == pXs))
    okx &= xdec & (jwX.min(axis=1) <= wz)
    sel = np.flatnonzero(okx)
    jzp = np.zeros(S, np.uint8); jzpw = np.full(S, 0.5); jzW = np.full((S, 2), np.inf)
    c0 = np.full(S, -1, np.int64); w0 = np.full(S, np.inf)
    gx0 = np.full(S, -1, np.int64); nfin = np.full(S, -1, np.int64); fsing = np.zeros(S, bool)
    finm = np.full((S, 4), -1, np.int64); zdec = np.zeros(S, bool)
    if len(sel):
        pos = {int(i): k for k, i in enumerate(selX)}
        synZ = syn['Z'][[pos[int(i)] for i in sel]]
        W_, Z_, X0, C0, W0 = gauge_rule.decode_x0(J, synZ, 'Z', skip_w=skipw)
        pr, pw = gauge_rule.summarize(W_, Z_)
        g_, nf_, si_ = gauge_rule.x0_features(J, X0)
        for t, x in enumerate(X0):
            if x is not None:
                x = np.asarray(x, dtype=np.int64)
                ff = x[J.fin_touch[x]][:4]
                finm[sel[t], :len(ff)] = ff
        jzp[sel] = pr; jzpw[sel] = pw; jzW[sel] = W_; c0[sel] = C0; w0[sel] = W0
        gx0[sel] = g_; nfin[sel] = nf_; fsing[sel] = si_; zdec[sel] = True
    t5 = time.time()
    res.update(joint_predX=pXs, joint_pwX=jpwX, joint_wX=jwX, x_c0=xc0, x_w0=xw0, x_ncat=xncat, x_catm=xcm,
               x_dec=xdec, jz_pred=jzp, jz_pwZ=jzpw, jz_wZ=jzW, jz_c0=c0, jz_w0=w0, gx0=gx0, nfin=nfin,
               fin_single=fsing, fin_mech=finm, z_dec=zdec)
    # final-slice single mechanisms of the joint Z model (for the safe-pair lists) and the cat-row mechanisms of X
    fs_idx = np.flatnonzero(J.fin_single)
    mz = J.hg['Z'].mech
    fs_rows = np.full((len(fs_idx), 8), -1, np.int64)
    for t, j in enumerate(fs_idx):
        rr = list(mz[j][0][0])[:8]
        fs_rows[t, :len(rr)] = rr
    mx = J.hg['X'].mech
    ct_idx = np.flatnonzero(ctm)
    ct_rows = np.full((len(ct_idx), 12), -1, np.int64)
    for t, j in enumerate(ct_idx):
        rr = list(mx[j][0][0])[:12]
        ct_rows[t, :len(rr)] = rr
    res.update(fs_idx=fs_idx, fs_rows=fs_rows, fs_obs=np.array([mz[j][0][1] for j in fs_idx], np.int64),
               fs_gauge=J.Lg[fs_idx], fs_p=J.hg['Z'].p[fs_idx], z_ne=J.hg['Z'].ne,
               ct_idx=ct_idx, ct_rows=ct_rows, ct_obs=np.array([mx[j][0][1] for j in ct_idx], np.int64),
               ct_p=J.hg['X'].p[ct_idx], cat_rows=np.asarray(J.cat_rows), x_ne=J.hg['X'].ne)
    # fired hand-off detectors of the X-decoded shots (ragged), for offline re-decoding
    dl = [np.flatnonzero(det[i]).astype(np.int32) for i in selX]
    res.update(hd_shots=selX.astype(np.int32), hd_off=np.concatenate([[0], np.cumsum([len(x) for x in dl])]).astype(np.int64),
               hd_ids=(np.concatenate(dl) if dl else np.zeros(0, np.int32)), cat_lab=o['cat_lab'].astype(np.uint8))
    aX = obs[:, 0] ^ o['predX_t'] ^ pXs
    res['F_jz'] = fidelity(shots.psi, aX, obs[:, 1] ^ o['predZ_t'] ^ jzp)
    fac_rate = H.fac_stats[1] / max(1, H.fac_stats[0])
    mt = H.meta
    res.update(n_total=shots.n_total, fac_attempts=H.fac_stats[0], fac_ok=H.fac_stats[1],
               V_cat_ticks=mt['factory']['qubit_ticks'] / max(fac_rate, 1e-9),
               TPR={'SI1000': 11.0, 'SD6': 6.0}[mt['noise']], V_main_full_ticks=int(H.cum[-1]), r=mt['r'],
               seed=seed, q=q, gauge_conflict=np.array(J.gauge_conflict, dtype=float),
               t_load=t_load, t_sim=t_sim, t_jinit=t_jinit, t_x=t4 - t3, t_z=t5 - t4, t_total=time.time() - t0,
               jstats=np.array([J.P.stats['ilp_fallback']['X'], J.P.stats['ilp_fallback']['Z'],
                                J.P.stats['skipped']['X'], J.P.stats['skipped']['Z']]))
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    np.savez_compressed(out + '.tmp.npz', **res)
    os.replace(out + '.tmp.npz', out)
    print('%s: r %d; %d pass-OK of %d; residual 0: %d, weight 1-2: %d; X-accepted (K0|K1) %d; sim %.0fs jinit %.0fs '
          'X %.0fs Z %.0fs; gauge conflicts %s; ILP X %d Z %d skipped X %d Z %d' % (
              os.path.basename(out), mt['r'], S, shots.n_total, int((rw == 0).sum()), int(((rw > 0) & (rw <= 2)).sum()),
              len(sel), t_sim, t_jinit, t4 - t3, t5 - t4, J.gauge_conflict, *res['jstats']), flush=True)


if __name__ == '__main__':
    main()
