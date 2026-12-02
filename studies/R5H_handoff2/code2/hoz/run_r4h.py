"""Hand-off of one decoded set-2 pass chunk under jointX, Z1 and Z1G on the same hand-off shots (agent R4H).

    python run_r4h.py <pir> <chunk_stem> <out.npz> <seed> <q> <tables_dir> [--limit N] [--skipw 40] [--circ DIR]

<chunk_stem>.jsonl(.gz), .jsonl.bb6.npz (production pass decode) and .engine.json.  The hand-off circuit is R2K's
(fixed source Z order, HANDOFF_ZSIGMA default) with the gauge observables Xbar_2..6 (hbuild.py, agent R4H).
Per pass-OK shot (production tl2s rule):
  X sector: joint decoder of agent B (pass + R_0 + source rounds + cat residuals) on every shot whose cat parities
            equal the target decoder's labels (cat_ok).
  Z sector: (jx) production pass decoder with a zero final round where D'_X = 0 (the adopted jointX rule);
            (jz) joint Z decoder (pass mirror + hand-off final slice) with the explicit lightest solution x0, its
            gauge flips gx0, the number of final-slice mechanisms in x0 (nfin) and whether they lie in the final slice
            only (fin_single), on every cat_ok shot.
The output keeps per shot the fields that summ_r4h.py needs (no detector records)."""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


def main():
    a = sys.argv[1:]
    pir, stem, out, seed, q, tdir = a[0], a[1], a[2], int(a[3]), float(a[4]), a[5]
    limit = int(a[a.index('--limit') + 1]) if '--limit' in a else None
    skipw = float(a[a.index('--skipw') + 1]) if '--skipw' in a else 40.0
    noX = '--noX' in a; nojx = '--nojx' in a          # test switches (cloud smoke test with the Z model only)
    if noX:
        os.environ['JOINT_SECTORS'] = 'Z'
    if os.path.exists(out):
        print('exists', out)
        return
    os.environ.setdefault('B_PROD_TABLES', tdir)
    os.environ.setdefault('B_TABLES', tdir)
    import numpy as np
    import hsim, jointdec, gauge_rule
    from post.decoders import fidelity
    p = float(os.path.basename(pir)[:-4].rsplit('_', 1)[1])
    t0 = time.time()
    circ = a[a.index('--circ') + 1] if '--circ' in a else os.path.join(
        os.path.dirname(os.path.abspath(out)), 'circ_' + os.path.basename(out)[:-4])
    H = hsim.Handoff(pir, circ, verbose=False)
    shots = hsim.PassShotsBB(stem, limit=limit)
    if '--window' in a:
        # attempts [a0, a1) of the chunk only (engine shot index 's'); n_total becomes a1 - a0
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
    res = dict(idx=o['idx'], shot=o['shot'], est_pass0=shots.est, F_pass0=shots.F, ps_src=o['ps_src'],
               ps_cat=o['ps_cat'], cat_ok=o['cat_ok'], est_t=o['est_t'], gapX_t=o['gapX_t'], gapZ_t=o['gapZ_t'],
               dp_x=o['dp_x'].astype(np.uint8), dfin_x=o['dfin_x'].astype(np.uint8), G=G,
               obs=obs.astype(np.uint8), predX_t=o['predX_t'], predZ_t=o['predZ_t'],
               pwX_pass0=shots.pwX, pwZ_pass0=shots.pwZ, wX_pass0=shots.wX, wZ_pass0=shots.wZ,
               cat_res=(det[:, H.i_cat] ^ o['cat_lab']).astype(np.uint8), src_fire=det[:, H.i_src].sum(axis=1),
               dpz_w=o['dp_z'].sum(axis=1))
    # ---- joint model, both sectors, on the cat_ok shots
    t2 = time.time()
    J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
    t_jinit = time.time() - t2
    sel = np.flatnonzero(o['cat_ok'])
    pXs = np.zeros(S, np.uint8); jpwX = np.full(S, 0.5); jwX = np.full((S, 2), np.inf)
    jzp = np.zeros(S, np.uint8); jzpw = np.full(S, 0.5); jzW = np.full((S, 2), np.inf)
    c0 = np.full(S, -1, np.int64); w0 = np.full(S, np.inf)
    gx0 = np.full(S, -1, np.int64); nfin = np.full(S, -1, np.int64); fsing = np.zeros(S, bool)
    finm = np.full((S, 4), -1, np.int64)          # x0's mechanisms that touch the final slice (first 4)
    t3 = time.time()
    if len(sel):
        syn = J.syndromes([shots.det[i] for i in sel], det[sel], o['dp_z'][sel], o['dp_x'][sel], o['cat_lab'][sel])
        if not noX:
            pred, pw, W_, Z_ = J.decode(syn['X'], 'X', skip_w=skipw)
            pXs[sel] = pred; jpwX[sel] = pw; jwX[sel] = W_
        t4 = time.time()
        W_, Z_, X0, C0, W0 = gauge_rule.decode_x0(J, syn['Z'], 'Z', skip_w=skipw)
        pr, pw = gauge_rule.summarize(W_, Z_)
        g_, nf_, si_ = gauge_rule.x0_features(J, X0)
        for t, x in enumerate(X0):
            if x is not None:
                x = np.asarray(x, dtype=np.int64)
                ff = x[J.fin_touch[x]][:4]
                finm[sel[t], :len(ff)] = ff
        jzp[sel] = pr; jzpw[sel] = pw; jzW[sel] = W_; c0[sel] = C0; w0[sel] = W0
        gx0[sel] = g_; nfin[sel] = nf_; fsing[sel] = si_
        t5 = time.time()
    else:
        t4 = t5 = time.time()
    res.update(joint_predX=pXs, joint_pwX=jpwX, joint_wX=jwX, jz_pred=jzp, jz_pwZ=jzpw, jz_wZ=jzW, jz_c0=c0,
               jz_w0=w0, gx0=gx0, nfin=nfin, fin_single=fsing, fin_mech=finm)
    # final-slice single mechanisms of the joint Z model (index, rows padded, obs, gauge) for offline pair rules
    fs_idx = np.flatnonzero(J.fin_single)
    mz = J.hg['Z'].mech
    fs_rows = np.full((len(fs_idx), 8), -1, np.int64)
    for t, j in enumerate(fs_idx):
        rr = list(mz[j][0][0])[:8]
        fs_rows[t, :len(rr)] = rr
    res.update(fs_idx=fs_idx, fs_rows=fs_rows, fs_obs=np.array([mz[j][0][1] for j in fs_idx], np.int64),
               fs_gauge=J.Lg[fs_idx], fs_p=J.hg['Z'].p[fs_idx], z_ne=J.hg['Z'].ne)
    # ---- jointX: production Z decode with a zero final round where D'_X = 0 (agent B's add_jx)
    need = np.flatnonzero(o['cat_ok'] & ~o['dp_x'].any(axis=1))
    jxp = np.zeros(S, np.uint8); jxpw = np.full(S, 0.5); jxW = np.full((S, 2), np.inf)
    if len(need) and not nojx:
        import hredecode
        os.environ['HANDOFF_KEEP_TABLES'] = '1'
        lk = os.path.join(tdir, 'lock_prod_' + os.path.basename(pir)[:-4])
        jointdec._lock(lk)
        try:
            import post.slicedec
            if os.environ.get('B_NO_MMAP') != '1':
                post.slicedec.SliceDecoder.tables = jointdec.MSliceDecoder.tables
            R = hredecode.ReDecoder(pir, p)
        finally:
            os.remove(lk)
        newfin = np.zeros((len(need), len(H.HX)), dtype=np.uint8)
        W_, Z_ = R.decode([shots.det[i] for i in need], 'Z', H.fin_x, newfin)
        pr, pw = hredecode.summarize(W_, Z_)
        jxp[need] = pr; jxpw[need] = pw; jxW[need] = W_
    t6 = time.time()
    res.update(jx_predZ=jxp, jx_pwZ=jxpw, jx_wZ=jxW)
    aX = obs[:, 0] ^ o['predX_t'] ^ pXs
    res['F_jx'] = fidelity(shots.psi, aX, obs[:, 1] ^ o['predZ_t'] ^ jxp)
    res['F_jz'] = fidelity(shots.psi, aX, obs[:, 1] ^ o['predZ_t'] ^ jzp)
    res['F_x0'] = fidelity(shots.psi, aX, obs[:, 1] ^ o['predZ_t'] ^ np.where(c0 >= 0, c0, jzp).astype(np.uint8))
    fac_rate = H.fac_stats[1] / max(1, H.fac_stats[0])
    mt = H.meta
    res.update(n_total=shots.n_total, fac_attempts=H.fac_stats[0], fac_ok=H.fac_stats[1],
               V_cat_ticks=mt['factory']['qubit_ticks'] / max(fac_rate, 1e-9),
               TPR={'SI1000': 11.0, 'SD6': 6.0}[mt['noise']], V_main_full_ticks=int(H.cum[-1]), r=mt['r'],
               seed=seed, q=q, gauge_conflict=np.array(J.gauge_conflict, dtype=float),
               t_load=t_load, t_sim=t_sim, t_jinit=t_jinit, t_x=t4 - t3, t_z=t5 - t4, t_jx=t6 - t5,
               t_total=time.time() - t0,
               jstats=np.array([J.P.stats['ilp_fallback']['X'], J.P.stats['ilp_fallback']['Z'],
                                J.P.stats['skipped']['X'], J.P.stats['skipped']['Z']]))
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    np.savez_compressed(out + '.tmp.npz', **res)
    os.replace(out + '.tmp.npz', out)
    print('%s: %d pass-OK of %d; cat_ok %d; D\'_X=0 among them %d; sim %.0fs jinit %.0fs X %.0fs Z %.0fs jx %.0fs; '
          'gauge conflicts %s; ILP X %d Z %d skipped X %d Z %d' % (
              os.path.basename(out), S, shots.n_total, len(sel), len(need), t_sim, t_jinit, t4 - t3, t5 - t4,
              t6 - t5, J.gauge_conflict, *res['jstats']), flush=True)


if __name__ == '__main__':
    main()
