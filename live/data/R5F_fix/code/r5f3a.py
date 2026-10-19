"""R5F_fix (round 5): set-3a part of the campaign harvest. harvest.py (R5F copy) calls set3a() for s3a, s3as, s3a_prod.
  s3a       R5G's adopted stack: s3arx circuit, P5X, Gf growth, D arm at 1e-3 and 5e-4. Fresh campaign chunks
            R5C_campaign/s3a_SI1000_<p>/s3arx.SI1000.<p>.s<seed> plus R5G's s3arx chunks s75001-08 at 1e-3
            (pass files in R5G_set3a/s3arx, growth files in R5G_set3a/grow).
  s3as      rx circuit with Gf growth: fresh campaign chunks s3asrx.SD6.<p>.s<seed> (old and new stack, same circuit)
            plus the reused rx chunks at 1e-3 (R4V s3rx, R2J s53201). Growth files next to the chunk or in R5G_set3a/grow.
  s3a_prod  production-circuit reference (set key 3a_prodcircuit): campaign chunks s3a.SI1000.<p>.s<seed> (s84001-84003)
            plus R4V's s71101-08 at 1e-3, growth from R5G_set3a/grow where it exists (s71101-08).
Growth arms follow R5G's g3a_points.py on the pooled chunks: score = -key in dB (lower is better), ZM in Z, A3 = quiet
catalyst preparations only (attempts n_total P(quiet)), a recovered shot enters growth only when its pass-side key
reaches 40 dB (Gf, identical to G for every cut above 40 dB), volume = vol3 pass volume + 2285.9 (SI1000) or 2282.5 (SD6)
qudit-rounds per grown shot. P(Y) points of every arm come from harvest.summary (dmc_lib: failures 1 - F > 1e-6 from
the exact engine record, 90% Poisson limits). D arms follow R5G's d_points.py on the chunks with <stem>.r5gD.npz,
paired with the same arms without D on the same chunks (prefix Dsub:)."""
import glob, json, os, re, sys, time
import numpy as np

H = R5G = G3P = RL = None
REC_MIN_DB = 40.0
CAP5 = 0.02
PREFIX = {'s3a': 's3arx', 's3as': 's3asrx', 's3a_prod': 's3a'}
WD = {'s3a': 's3a', 's3as': 's3as', 's3a_prod': 's3a'}          # campaign folder and points-file design name


def bind(h):
    """h: the harvest module (DATA, R5, QROOT, NOISE, SET, ADOPT, summary, run_family)"""
    global H, R5G, G3P, RL
    H = h
    R5G = h.DATA + '/R5G_set3a'
    if R5G + '/code' not in sys.path:
        sys.path.insert(0, R5G + '/code')
    import r5lib
    import g3a_points
    RL, G3P = r5lib, g3a_points


def seed_of(st):
    return re.search(r'\.s(\d+)$', st).group(1)


def fresh_stems(design, noise, p):
    """finished campaign chunks of the design's circuit (the job's points file exists, so its pass stages ran)"""
    W = '%s/%s_%s_%s' % (H.R5, WD[design], noise, p)
    out = []
    for f in sorted(glob.glob('%s/points_%s_%s_%s_s*.json' % (W, WD[design], noise, p))):
        st = '%s/%s.%s.%s.s%s' % (W, PREFIX[design], noise, p, re.search(r'_s(\d+)\.json$', f).group(1))
        if os.path.exists(st + '.engine.json') and os.path.exists(st + '.cand.npz') and glob.glob(st + '.jsonl.q*.npz'):
            out.append(st)
    return out


def reuse_stems(design, p):
    """reused held-out chunks of the same circuit (1e-3 only) with the pass files the s3a family loader needs"""
    if p != '0.001':
        return []
    if design == 's3a':
        st = sorted(glob.glob(R5G + '/s3arx/s3arx.SI1000.0.001.s750*.engine.json'))
        need = ('.cand.npz', '.rs5.npz', '.xw.npz')
    elif design == 's3a_prod':
        st = sorted(glob.glob(H.DATA + '/R4V_verify/s3a/s3a.SI1000.0.001.s711*.engine.json'))
        need = ('.cand.npz', '.rs5.npz', '.xw.npz')
    else:
        st = sorted(glob.glob(H.DATA + '/R4V_verify/s3rx/s3asrx.SD6.0.001.s*.engine.json'))
        st += sorted(glob.glob(H.DATA + '/R2J_steane/heldout/s3asrx.SD6.0.001.s53201.engine.json'))
        need = ('.cand.npz',)
    st = [f[:-12] for f in st]
    return [s for s in st if all(os.path.exists(s + x) for x in need) and glob.glob(s + '.jsonl.q*.npz')]


def growth_files(st, fresh):
    """(production, recovered) growth npz of a chunk. A campaign chunk counts once its job wrote the gpoints file
    (growth stages done). Files sit next to the chunk (campaign jobs) or in R5G_set3a/grow (R5G's chunks)."""
    b, d = os.path.basename(st), os.path.dirname(st)
    if fresh and not glob.glob('%s/gpoints_*_s%s.json' % (d, seed_of(st))):
        return None, None
    for g in (d, R5G + '/grow'):
        fp = '%s/%s.g3a_p.npz' % (g, b)
        if os.path.exists(fp):
            return fp, '%s/%s.g3a_r.npz' % (g, b)
    return None, None


def pir_of(stems):
    for st in stems:
        b = os.path.basename(st).split('.')
        nm = '%s_%s_%s.pir' % (b[0], b[1], '.'.join(b[2:-1]))
        for c in (os.path.join(os.path.dirname(st), 'pir_' + b[-1], nm), H.QROOT + '/root/home/claude/work/protosim/runs/pir/' + nm,
                  H.DATA + '/R2J_steane/pir/' + nm):
            if os.path.exists(c):
                return c
    return None


def g3a_pool(stems, fresh_set):
    """R5G's g3a_points.py arms over the pooled chunks; returns arms as (score, bad, attempts, volume)"""
    keys = ('ps', 'pb', 'pq', 'pid', 'gp_s', 'gp_b', 'gm_s', 'gm_b', 'rc_s', 'rc_b', 'rj_s', 'rj_b', 'rx_s', 'rx_b',
            'rq', 'rxq', 'rid', 'rxid', 'xs', 'xb', 'cs', 'cb')
    C = {k: [] for k in keys}
    nt = nrows = nquiet = 0
    used, engs, skipped = [], [], []
    p5_all = True
    info = dict(zm_changed_prod=0, zm_changed_rec=0, xw_differs=0, n_p=0, n_r=0, n_r_grown=0)
    for ci, st in enumerate(stems):
        b = os.path.basename(st)
        fp, fr = growth_files(st, st in fresh_set)
        if fp is None:
            skipped.append(b + ': no growth file'); continue
        c = np.load(st + '.cand.npz')
        has_rec = 'idx_rec' in c.files and len(c['idx_rec']) > 0
        if has_rec and not os.path.exists(fr):
            skipped.append(b + ': no recovered growth file'); continue
        e = int(json.load(open(st + '.engine.json'))['agg']['shots'])
        z = np.load(sorted(glob.glob(st + '.jsonl.q*.npz'))[0])
        gp = np.load(fp)
        if not np.array_equal(gp['p_idx'], c['idx_ok']):
            skipped.append(b + ': production set differs'); continue
        pe = 0.75 * z['pwX'] + z['pwZ']; pq = c['quiet_ok'].astype(bool); pid = ci * 10 ** 7 + c['idx_ok'].astype(np.int64)
        gZm, FZm, nch = G3P.zm(gp, 'p_')
        info['zm_changed_prod'] += nch; info['n_p'] += len(FZm)
        rec = None
        if has_rec:
            gr = np.load(fr)
            P_ = np.searchsorted(c['idx_rec'], gr['r_idx'])
            if not np.array_equal(c['idx_rec'][np.minimum(P_, len(c['idx_rec']) - 1)], gr['r_idx']):
                skipped.append(b + ': recovered set differs'); continue
            cc = {k: c[k][P_] for k in ('est_cat', 'pwX', 'pwZ', 'F', 'quiet_rec', 'idx_rec')}
            rq = cc['quiet_rec'].astype(bool); rid = ci * 10 ** 7 + cc['idx_rec'].astype(np.int64)
            rgZm, rFZm, nchr = G3P.zm(gr, 'r_')
            gC = G3P.gdb(cc['est_cat'] + 0.75 * cc['pwX'])
            kc = gC >= REC_MIN_DB
            rec = dict(rc_s=-np.minimum(np.minimum(gr['r_gX'], rgZm), gC)[kc], rc_b=(1 - rFZm)[kc],
                       rj_s=-np.minimum(np.minimum(gr['r_gX'], gr['r_gZ']), gC)[kc], rj_b=(1 - gr['r_F'])[kc],
                       rq=rq[kc], rid=rid[kc], cs=(0.75 * cc['pwX'] + cc['pwZ'] + cc['est_cat'])[kc], cb=(1 - cc['F'])[kc])
            if os.path.exists(st + '.rs5.npz') and os.path.exists(st + '.xw.npz') and 'r_gXB' in gr.files:
                r5 = np.load(st + '.rs5.npz'); xw = np.load(st + '.xw.npz')
                e5 = (r5['est_cat5'] if 'est_cat5' in r5.files else r5['est_cat'])[P_]
                pwXW = xw['pwXW'][P_]
                same = gr['r_pXB'] == gr['r_pX']
                gXW = np.where(same, np.minimum(gr['r_gX'], gr['r_gXB']), np.minimum(gr['r_gX'], -gr['r_gXB']))
                gC5 = G3P.gdb(e5 + 0.75 * pwXW)
                k5 = (e5 < CAP5) & (gC5 >= REC_MIN_DB)
                rec.update(rx_s=(-np.minimum(np.minimum(gXW, rgZm), gC5))[k5], rx_b=(1 - rFZm)[k5], rxq=rq[k5], rxid=rid[k5],
                           xs=(0.75 * pwXW + cc['pwZ'] + e5)[k5], xb=(1 - cc['F'])[k5])
                info['xw_differs'] += int((~same).sum())
            else:
                p5_all = False
            info['zm_changed_rec'] += nchr; info['n_r'] += len(c['idx_rec']); info['n_r_grown'] += int(kc.sum())
        for k, v in (('ps', pe), ('pb', 1 - z['F']), ('pq', pq), ('pid', pid), ('gp_s', -np.minimum(gp['p_gX'], gp['p_gZ'])),
                     ('gp_b', 1 - gp['p_F']), ('gm_s', -np.minimum(gp['p_gX'], gZm)), ('gm_b', 1 - FZm)):
            C[k].append(v)
        for k, v in (rec or {}).items():
            C[k].append(v)
        nt += e; nrows += int(c['n_rows']); nquiet += int(c['n_quiet']); used.append(st); engs.append(st + '.engine.json')
    if not used:
        return None
    cat = lambda k, dt=float: np.concatenate(C[k]).astype(dt) if C[k] else np.zeros(0, dt)  # noqa: E731
    pq, pid, rq, rid = cat('pq', bool), cat('pid', np.int64), cat('rq', bool), cat('rid', np.int64)
    rxq, rxid = cat('rxq', bool), cat('rxid', np.int64)
    pqu = nquiet / nrows
    noise = os.path.basename(used[0]).split('.')[1]
    pir = pir_of(used)
    v = RL.vol3(pir, engs, G3P.R2J) if pir else None
    VG = G3P.GQR[noise]
    Vp = v['V_attempt'] * nt if v else None
    VpA3 = (pqu * v['V_attempt'] + (1 - pqu) * v['V_restart']) * nt if v else None
    npr, nrc, nrx = len(pid), len(rid), len(rxid)
    nprq, nrcq, nrxq = int(pq.sum()), int(rq.sum()), int(rxq.sum())

    def V_(base, n):
        return (base + VG * n) if base is not None else None
    ps, pb, gp_s, gp_b, gm_s, gm_b = cat('ps'), cat('pb'), cat('gp_s'), cat('gp_b'), cat('gm_s'), cat('gm_b')
    A = {'P:PROD': (ps, pb, pid, nt, Vp),
         'G:prod': (gp_s, gp_b, pid, nt, V_(Vp, npr)),
         'G:prod+A3': (gp_s[pq], gp_b[pq], pid[pq], nt * pqu, V_(VpA3, nprq)),
         'G:ZM': (gm_s, gm_b, pid, nt, V_(Vp, npr)),
         'G:ZM+A3': (gm_s[pq], gm_b[pq], pid[pq], nt * pqu, V_(VpA3, nprq))}
    if nrc:
        cs, cb, rc_s, rc_b, rj_s, rj_b = cat('cs'), cat('cb'), cat('rc_s'), cat('rc_b'), cat('rj_s'), cat('rj_b')
        A['P:CAND+A3'] = (np.r_[ps[pq], cs[rq]], np.r_[pb[pq], cb[rq]], np.r_[pid[pq], rid[rq]], nt * pqu, VpA3)
        A['G:J+CAND'] = (np.r_[gp_s, rj_s], np.r_[gp_b, rj_b], np.r_[pid, rid], nt, V_(Vp, npr + nrc))
        A['G:ZM+CAND'] = (np.r_[gm_s, rc_s], np.r_[gm_b, rc_b], np.r_[pid, rid], nt, V_(Vp, npr + nrc))
        A['G:ZM+CAND+A3'] = (np.r_[gm_s[pq], rc_s[rq]], np.r_[gm_b[pq], rc_b[rq]], np.r_[pid[pq], rid[rq]], nt * pqu,
                             V_(VpA3, nprq + nrcq))
    if nrx and p5_all:
        xs, xb, rx_s, rx_b = cat('xs'), cat('xb'), cat('rx_s'), cat('rx_b')
        A['P:P5X+A3'] = (np.r_[ps[pq], xs[rxq]], np.r_[pb[pq], xb[rxq]], np.r_[pid[pq], rxid[rxq]], nt * pqu, VpA3)
        A['G:ZM+P5X'] = (np.r_[gm_s, rx_s], np.r_[gm_b, rx_b], np.r_[pid, rxid], nt, V_(Vp, npr + nrx))
        A['G:ZM+P5X+A3'] = (np.r_[gm_s[pq], rx_s[rxq]], np.r_[gm_b[pq], rx_b[rxq]], np.r_[pid[pq], rxid[rxq]], nt * pqu,
                            V_(VpA3, nprq + nrxq))
    RA = {k: RL.Arm(s, b, i, n, V, k) for k, (s, b, i, n, V) in A.items()}
    tests = {}
    for a1, a0 in (('G:ZM+A3', 'G:prod+A3'), ('G:ZM+CAND+A3', 'G:prod+A3'), ('G:ZM+P5X+A3', 'G:prod+A3'),
                   ('G:ZM+P5X+A3', 'G:ZM+CAND+A3')):
        if a1 in RA and a0 in RA:
            tests['%s vs %s' % (a1, a0)] = RL.paired(RA[a0], RA[a1])
    info.update(n_prod=npr, n_rec_grown=nrc, n_p5x=nrx, p5x_all=p5_all, pir=pir, growth_fail_ZM_all=int((gm_b > RL.FAIL).sum()))
    arms = {k: H.summary(s, b, n, V) for k, (s, b, i, n, V) in A.items()}
    return dict(n_chunks=len(used), n_total=nt, p_quiet=pqu, arms=arms, tests=tests, info=info, skipped=skipped,
                chunks=[os.path.basename(s) for s in used], rec_min_db=REC_MIN_DB, vol=v,
                note='R5G g3a_points rules on pooled chunks; Gf: recovered shots grown when their pass key >= 40 dB')


def d_pool(stems):
    """R5G's d_points.py arms (D = XZ_hyb on production shots with est >= 1e-5) on the chunks with r5gD.npz"""
    K = {k: [] for k in ('pe', 'peD', 'pb', 'pbD', 'pq', 'pid', 'ce', 'cb', 'cq', 'cid', 'xe', 'xb', 'xq', 'xid')}
    cal = dict(sel=0, moved=0, moved_fail=0, moved_sum_est=0.0, gained=0, lost=0, fail_prod_sel=0, fail_D_sel=0, nmis=0)
    nt = nrows = nquiet = 0; used, engs = [], []; p5 = True
    for ci, st in enumerate(stems):
        z = np.load(sorted(glob.glob(st + '.jsonl.q*.npz'))[0]); c = np.load(st + '.cand.npz'); d = np.load(st + '.r5gD.npz')
        n = int(json.load(open(st + '.engine.json'))['agg']['shots'])
        pe = 0.75 * z['pwX'] + z['pwZ']; pb = 1 - z['F']
        if not (np.allclose(pe[d['sel']], d['est_prod']) and np.allclose(z['F'][d['sel']], d['F_prod'])):
            cal.setdefault('mismatch', []).append(os.path.basename(st)); continue
        peD, pbD = pe.copy(), pb.copy()
        peD[d['sel']] = d['est_D']; pbD[d['sel']] = 1 - d['F_D']
        pq = c['quiet_ok'].astype(bool); pid = ci * 10 ** 7 + c['idx_ok'].astype(np.int64)
        for k, v in (('pe', pe), ('peD', peD), ('pb', pb), ('pbD', pbD), ('pq', pq), ('pid', pid)):
            K[k].append(v)
        if 'idx_rec' in c.files and len(c['idx_rec']):
            rq = c['quiet_rec'].astype(bool); rid = ci * 10 ** 7 + c['idx_rec'].astype(np.int64)
            K['ce'].append(0.75 * c['pwX'] + c['pwZ'] + c['est_cat']); K['cb'].append(1 - c['F']); K['cq'].append(rq); K['cid'].append(rid)
            if os.path.exists(st + '.rs5.npz') and os.path.exists(st + '.xw.npz'):
                r5 = np.load(st + '.rs5.npz'); x = np.load(st + '.xw.npz')
                e5 = r5['est_cat5'] if 'est_cat5' in r5.files else r5['est_cat']
                k5 = e5 < CAP5
                K['xe'].append((0.75 * x['pwXW'] + c['pwZ'] + e5)[k5]); K['xb'].append((1 - c['F'])[k5]); K['xq'].append(rq[k5]); K['xid'].append(rid[k5])
            else:
                p5 = False
        b0 = (1 - d['F_prod']) > RL.FAIL; b1 = (1 - d['F_D']) > RL.FAIL; mv = d['est_D'] < 1e-7
        cal['sel'] += len(d['sel']); cal['moved'] += int(mv.sum()); cal['moved_fail'] += int((mv & b1).sum())
        cal['moved_sum_est'] += float(d['est_D'][mv].sum()); cal['gained'] += int((b1 & ~b0).sum()); cal['lost'] += int((b0 & ~b1).sum())
        cal['fail_prod_sel'] += int(b0.sum()); cal['fail_D_sel'] += int(b1.sum()); cal['nmis'] += int(d['nmis']) if 'nmis' in d.files else 0
        nt += n; nrows += int(c['n_rows']); nquiet += int(c['n_quiet']); used.append(st); engs.append(st + '.engine.json')
    if not used:
        return None
    cat = lambda k, dt=float: np.concatenate(K[k]).astype(dt) if K[k] else np.zeros(0, dt)  # noqa: E731
    pe, peD, pb, pbD, pq, pid = cat('pe'), cat('peD'), cat('pb'), cat('pbD'), cat('pq', bool), cat('pid', np.int64)
    ce, cb, cq, cid = cat('ce'), cat('cb'), cat('cq', bool), cat('cid', np.int64)
    pqu = nquiet / nrows
    pir = pir_of(used)
    v = RL.vol3(pir, engs, G3P.R2J) if pir else None
    V = v['V_attempt'] * nt if v else None
    VA3 = (pqu * v['V_attempt'] + (1 - pqu) * v['V_restart']) * nt if v else None
    A = {'PROD': (pe, pb, pid, nt, V), 'PROD+D': (peD, pbD, pid, nt, V),
         'CAND+A3': (np.r_[pe[pq], ce[cq]], np.r_[pb[pq], cb[cq]], np.r_[pid[pq], cid[cq]], nt * pqu, VA3),
         'CAND+A3+D': (np.r_[peD[pq], ce[cq]], np.r_[pbD[pq], cb[cq]], np.r_[pid[pq], cid[cq]], nt * pqu, VA3)}
    if p5 and K['xe']:
        xe, xb, xq, xid = cat('xe'), cat('xb'), cat('xq', bool), cat('xid', np.int64)
        A['P5X+A3'] = (np.r_[pe[pq], xe[xq]], np.r_[pb[pq], xb[xq]], np.r_[pid[pq], xid[xq]], nt * pqu, VA3)
        A['P5X+A3+D'] = (np.r_[peD[pq], xe[xq]], np.r_[pbD[pq], xb[xq]], np.r_[pid[pq], xid[xq]], nt * pqu, VA3)
    RA = {k: RL.Arm(s, b, i, n, VV, k) for k, (s, b, i, n, VV) in A.items()}
    tests = {'%s+D vs %s' % (k, k): RL.paired(RA[k], RA[k + '+D']) for k in ('PROD', 'CAND+A3', 'P5X+A3') if k in RA}
    arms = {k: H.summary(s, b, n, VV) for k, (s, b, i, n, VV) in A.items()}
    return dict(n_chunks=len(used), n_total=nt, p_quiet=pqu, arms=arms, tests=tests, calib=cal,
                chunks=[os.path.basename(s) for s in used], note='R5G d_points rules; D on production shots with est >= 1e-5')


def set3a(design, p):
    noise = H.NOISE[design]
    fresh = fresh_stems(design, noise, p)
    rp = reuse_stems(design, p)
    out = dict(design=design, set=H.SET[design], noise=noise, p=p, family='s3a', adopted=H.ADOPT[design], circuit=PREFIX[design],
               fresh=[os.path.basename(s) for s in fresh], reuse_pass=[os.path.basename(s) for s in rp], reuse_growth=[],
               growth_chunks=[], d_chunks=[], nogrowth=None, growth=None, time=time.strftime('%Y-%m-%d %H:%M:%S'))
    if fresh or rp:
        r = H.run_family('s3a', fresh + rp)
        out['nogrowth'] = dict(n_chunks=r['n_chunks'], n_total=r['n_total'], error=r.get('error'), arms=dict(r.get('arms', {})))
        if design == 's3a':
            ds = [s for s in fresh if os.path.exists(s + '.r5gD.npz')
                  and glob.glob('%s/dpoints_*_s%s.json' % (os.path.dirname(s), seed_of(s)))]
            if ds:
                try:
                    d = d_pool(ds)
                except Exception:
                    import traceback
                    d = dict(error=traceback.format_exc()[-2000:])
                if d and d.get('arms'):
                    for k, v in d['arms'].items():
                        out['nogrowth']['arms']['Dsub:' + k] = v
                    out['nogrowth']['d'] = {k: v for k, v in d.items() if k != 'arms'}
                    out['d_chunks'] = d['chunks']
                elif d:
                    out['nogrowth']['d'] = d
    fset = set(fresh)
    gs = [s for s in fresh + rp if growth_files(s, s in fset)[0]]
    if gs:
        try:
            g = g3a_pool(gs, fset)
        except Exception:
            import traceback
            g = dict(error=traceback.format_exc()[-2000:], arms={})
        if g:
            out['growth'] = g
            out['growth_chunks'] = g.get('chunks', [])
            out['reuse_growth'] = [os.path.basename(s) for s in rp if os.path.basename(s) in set(g.get('chunks', []))]
    return out
