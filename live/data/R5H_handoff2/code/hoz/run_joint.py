"""Hand-off of one set-2 pass chunk under the production 'better' rule and the joint rule, on the same hand-off shots
(agent B_handoff2).

    python run_joint.py <pir> <chunk_stem> <out.npz> <seed> <q> <tables_dir> [--limit N] [--skipw 40]

<chunk_stem>.jsonl(.gz), .jsonl.bb6.npz and .engine.json as written by the production pass job.  The hand-off shots
come from hsim.Handoff.process (the production simulator, unchanged apart from returning the detector record).
'better' is evaluated exactly as src/run_chunk.py does.  The joint rule keeps the label check and the target decoder
and replaces the strict source rounds, the strict readout and the stored pass decode by the joint source decoder
(jointdec.py) on every shot that passes the label check.
"""
import os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)


class NoPassShots:
    """OK shots of an engine chunk without a stored pass decode (the tl2s rule of post/softbb.SoftBB.load, applied to
    <stem>.jsonl or .jsonl.gz).  The pass decode is then run only where a rule needs it."""
    def __init__(self, stem, A, limit=None):
        import gzip, json
        import numpy as np
        import hsim
        f = stem + '.jsonl.gz' if os.path.exists(stem + '.jsonl.gz') else stem + '.jsonl'
        op = gzip.open if f.endswith('.gz') else open
        keep = []
        with op(f, 'rt') as fh:
            for line in fh:
                d = json.loads(line)
                if d.get('st') in ('accepted', 'completed') and 'fin' in d:
                    keep.append(d)
        S = len(keep)
        D = np.zeros((S, A.ndet), dtype=np.uint8)
        for i, d in enumerate(keep):
            for j in d.get('det', []):
                D[i, j] = 1
        ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
        fin = [d['fin'] for d in keep]
        if A.qrule is not None:
            catok, Mq = A.qrule.accept(D, fin)
            lam = A.qrule.lam(Mq)
        else:
            lam, syn0 = A.catfinal.decode(fin, correct=False)
            lam = np.asarray(lam); catok = np.asarray(syn0) & A.cser.accept_matrix2(D)
        ok = (lam == 1) & catok & ~(D[:, ps].any(axis=1))
        idx = np.flatnonzero(ok)
        if limit:
            idx = idx[:limit]
        self.n_total = int(json.load(open(stem + '.engine.json'))['agg']['shots'])
        self.n_rows = S
        self.idx = idx
        self.fx = np.array([hsim.bits(keep[i]['fx']) for i in idx], dtype=np.uint8).reshape(len(idx), -1)
        self.fz = np.array([hsim.bits(keep[i]['fz']) for i in idx], dtype=np.uint8).reshape(len(idx), -1)
        self.psi = np.array([[keep[i]['psi'][0] + 1j * keep[i]['psi'][1], keep[i]['psi'][2] + 1j * keep[i]['psi'][3]]
                             for i in idx]).reshape(-1, 2)
        self.det = [keep[i].get('det', []) for i in idx]
        self.shot = np.array([keep[i].get('s') for i in idx])
        n = len(idx)
        self.F = np.full(n, np.nan); self.est = np.full(n, np.nan)
        self.predX = np.zeros(n, np.uint8); self.predZ = np.zeros(n, np.uint8)
        self.pwX = np.full(n, 0.5); self.pwZ = np.full(n, 0.5)
        self.wX = np.full((n, 2), np.inf); self.wZ = np.full((n, 2), np.inf)
        self.W = 20


def main():
    a = sys.argv[1:]
    pir, stem, out, seed, q, tdir = a[0], a[1], a[2], int(a[3]), float(a[4]), a[5]
    limit = int(a[a.index('--limit') + 1]) if '--limit' in a else None
    skipw = float(a[a.index('--skipw') + 1]) if '--skipw' in a else 40.0
    nopass = '--nopass' in a
    if '--wait' in a and not nopass:
        # wait for the pass job of this chunk (decode written and the record compressed), up to 3 hours
        t_w = time.time()
        while not (os.path.exists(stem + '.jsonl.bb6.npz') and os.path.exists(stem + '.jsonl.gz')
                   and not os.path.exists(stem + '.jsonl')):
            if time.time() - t_w > 10800:
                raise SystemExit('pass chunk not ready: ' + stem)
            time.sleep(20)
    if os.path.exists(out):
        print('exists', out)
        return
    os.environ.setdefault('B_PROD_TABLES', tdir)
    os.environ.setdefault('B_TABLES', tdir)
    import numpy as np
    import hsim, jointdec
    from post.decoders import fidelity
    p = float(os.path.basename(pir)[:-4].rsplit('_', 1)[1])
    t0 = time.time()
    circ = os.path.join(os.path.dirname(os.path.abspath(out)), 'circ_' + os.path.basename(out)[:-4])
    H = hsim.Handoff(pir, circ, verbose=False)
    J = None
    if nopass:
        J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
        shots = NoPassShots(stem, J.A, limit=limit)
    else:
        shots = hsim.PassShotsBB(stem, limit=limit)
    t_load = time.time() - t0
    o = H.process(shots, seed, decode_all=True)
    t_sim = time.time() - t0 - t_load
    M = hsim.rule_masks(o)
    det, obs = o['det'], o['obs']
    S = len(shots.idx)
    res = dict(idx=o['idx'], shot=o['shot'], est_pass0=shots.est, F_pass0=shots.F, ps_src=o['ps_src'],
               ps_cat=o['ps_cat'], dpz0=~o['dp_z'].any(1), dpx0=~o['dp_x'].any(1), cat_ok=o['cat_ok'],
               gapX_t=o['gapX_t'], gapZ_t=o['gapZ_t'], est_t=o['est_t'],
               better_Vmain=o['better_Vmain'].astype(np.int64), better_ncat=o['better_ncat'])
    # ---- production 'better' rule (copy of src/run_chunk.process_batch for this rule)
    t1 = time.time()
    m = M['better']
    acc = m['acc']
    predX = shots.predX.copy(); predZ = shots.predZ.copy()
    pwX = shots.pwX.copy(); pwZ = shots.pwZ.copy(); wX = shots.wX.copy(); wZ = shots.wZ.copy()
    redec = np.zeros(S, dtype=np.uint8)
    R = None
    for sec, keep, fin_ids, dp in (('X', m['keepX'], H.fin_z, o['dp_z']), ('Z', m['keepZ'], H.fin_x, o['dp_x'])):
        if nopass:
            keep = np.zeros(S, bool)        # no stored decode: X with D'_Z (= D_final_Z where kept), Z with zero
        need = np.flatnonzero(acc & ~keep)
        if not len(need):
            continue
        if R is None:
            import hredecode
            os.environ['HANDOFF_KEEP_TABLES'] = '1'
            lk = os.path.join(tdir, 'lock_prod_' + os.path.basename(pir)[:-4])
            jointdec._lock(lk)
            try:
                # production tables as memory-mapped .npy files (same tables, shared between the processes of a point)
                import post.slicedec
                if os.environ.get('B_NO_MMAP') != '1':
                    post.slicedec.SliceDecoder.tables = jointdec.MSliceDecoder.tables
                R = hredecode.ReDecoder(pir, p)
            finally:
                os.remove(lk)
        import hredecode
        newfin = np.zeros((len(need), dp.shape[1]), dtype=np.uint8) if m['newfin'][sec] == 'zero' else dp[need]
        W_, Z_ = R.decode([shots.det[i] for i in need], sec, fin_ids, newfin)
        pr, pw = hredecode.summarize(W_, Z_)
        if sec == 'X':
            predX[need] = pr; pwX[need] = pw; wX[need] = W_
        else:
            predZ[need] = pr; pwZ[need] = pw; wZ[need] = W_
        redec[need] = 1
    est_pass = hsim.est_bb(pwX, pwZ, wX, wZ, shots.W)
    F = fidelity(shots.psi, o['a_h'] ^ predX, o['b_h'] ^ predZ)
    ok = acc & np.isfinite(est_pass)
    res['better_acc'] = acc
    res['better_F'] = np.where(ok, F, np.nan)
    res['better_est'] = np.where(ok, est_pass + o['est_t'], np.inf)
    res['better_redec'] = redec
    t_base = time.time() - t1
    if R is not None:
        del R
    # ---- joint rule
    t2 = time.time()
    if J is None:
        J = jointdec.JointModel(pir, H, q, tdir, verbose=False)
    t_jinit = time.time() - t2
    sel = np.flatnonzero(o['cat_ok'])
    part = a[a.index('--part') + 1] if '--part' in a else None
    if part:
        k_, n_ = (int(x) for x in part.split('/'))
        sel = sel[k_::n_]
    pXs = np.zeros(S, np.uint8); pZs = np.zeros(S, np.uint8)
    jpwX = np.full(S, 0.5); jpwZ = np.full(S, 0.5)
    jwX = np.full((S, 2), np.inf); jwZ = np.full((S, 2), np.inf)
    if len(sel):
        syn = J.syndromes([shots.det[i] for i in sel], det[sel], o['dp_z'][sel], o['dp_x'][sel], o['cat_lab'][sel])
        for s in 'XZ':
            pred, pw, W_, Z_ = J.decode(syn[s], s, skip_w=skipw)
            if s == 'X':
                pXs[sel] = pred; jpwX[sel] = pw; jwX[sel] = W_
            else:
                pZs[sel] = pred; jpwZ[sel] = pw; jwZ[sel] = W_
    aj = obs[:, 0] ^ o['predX_t'] ^ pXs
    bj = obs[:, 1] ^ o['predZ_t'] ^ pZs
    Fj = fidelity(shots.psi, aj, bj)
    res['joint_acc0'] = o['cat_ok']
    if part:
        res['part_sel'] = sel
    res['joint_F'] = np.where(o['cat_ok'], Fj, np.nan)
    res['joint_pwX'] = jpwX; res['joint_pwZ'] = jpwZ; res['joint_wX'] = jwX; res['joint_wZ'] = jwZ
    res['joint_predX'] = pXs; res['joint_predZ'] = pZs
    t_joint = time.time() - t2
    import add_jx
    res = add_jx.add_jx(res, o, shots, H, pir, p, tdir, sel_only=(sel if part else None))
    fac_rate = H.fac_stats[1] / max(1, H.fac_stats[0])
    mt = H.meta
    res.update(n_total=shots.n_total, fac_attempts=H.fac_stats[0], fac_ok=H.fac_stats[1],
               V_cat_ticks=mt['factory']['qubit_ticks'] / max(fac_rate, 1e-9), TPR={'SI1000': 11.0, 'SD6': 6.0}[mt['noise']],
               V_main_full_ticks=int(H.cum[-1]), r=mt['r'], seed=seed, q=q,
               t_load=t_load, t_sim=t_sim, t_base=t_base, t_jinit=t_jinit, t_joint=t_joint, t_total=time.time() - t0,
               nopass=int(nopass), jstats=np.array([J.P.stats['ilp_fallback']['X'], J.P.stats['ilp_fallback']['Z'],
                                J.P.stats['skipped']['X'], J.P.stats['skipped']['Z']]))
    os.makedirs(os.path.dirname(os.path.abspath(out)), exist_ok=True)
    np.savez(out, **res)
    nb = int(np.isfinite(res['better_est']).sum())
    print('%s: %d pass-OK of %d; better acc %d (redec %d); joint label-check pass %d; sim %.0fs base %.0fs '
          'joint init %.0fs decode %.0fs; ILP X %d Z %d, skipped X %d Z %d' % (
              os.path.basename(out), S, shots.n_total, nb, int(redec.sum()), len(sel), t_sim, t_base, t_jinit,
              t_joint - t_jinit, *res['jstats']), flush=True)


if __name__ == '__main__':
    main()
