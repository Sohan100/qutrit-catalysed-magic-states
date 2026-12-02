"""R4V FINAL_STACK: P(Y) points of the adopted stack (and production, for reference) from finished chunks of one design
and noise point.  Counted failures 1 - F > 1e-6 from the exact engine record, P = mean infidelity of the accepted
shots, 90% Poisson limits (chi-square, as dmc_lib), yield Y = accepted / all attempts (engine aborts included).
    python points.py <family> <out.json> <stem glob> [<stem glob> ...]
family: compact (dev17l, dev22q), deep (dev18j, dev22j), s3a (s3a, s3as), s2k (pass and hand-off).
A stem is a chunk path without extension: <dir>/<design>.<noise>.<p>.s<seed>.
Arms per family (keys of 'arms' in the output):
  compact  pass:prod, pass:C, pass:CD (when <stem>.r2iD.npz exist), grow:prod, grow:ZM+C (adopted: B circuit, C, ZM)
  deep     pass:prod, pass:C' (C v3, total est < 1e-2), pass:P4m (when <stem>.p5.npz exist), pass:P4m+D (and
           <stem>.dport.npz), grow:prod, grow:ZM+C'
  s3a      PROD, CAND, CAND+A3, P5X+A3 (when <stem>.rs5.npz and <stem>.xw.npz exist)
  s2k      pass:prod, pass:catEW30, ho:better, ho:jointX (when <dir>/../ho/<name>.npz exist)
Each arm: n_total, n_acc, Ymax, P at a grid of Y, Y at P for P in (1e-4 ... 1e-7), qudit-rounds per accepted state at
each point where the chunks carry volume files.
"""
import glob, json, os, sys
import numpy as np
from scipy.stats import chi2

ROOTS = ('@QCAT_ROOT@', os.path.expanduser('~/mnt/qcat'))
QROOT = os.environ.get('QROOT') or next((r for r in ROOTS if os.path.isdir(r + '/data')), '@QCAT_ROOT@')
CODE = {'r2i': QROOT + '/data/R2I_compact/code', 'stack': os.path.dirname(os.path.abspath(__file__)),
        'dmc': QROOT + '/root@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', 'r2j': QROOT + '/data/R2J_steane/code',
        'b': QROOT + '/data/B_handoff2/code', 'pir': QROOT + '/root@QCAT_ROOT@/root/home/claude/work/protosim/runs/pir'}
for _p in ('@QCAT_ROOT@/data/R2I_compact/code', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc'):
    if os.path.isdir(_p):
        CODE['r2i' if 'R2I' in _p else 'dmc'] = _p
CODE['r2i'] = CODE['stack']      # R7D: r2i_table from this folder (growth volume follows STACK_GROWTH_D)
for k in ('dmc', 'stack'):
    sys.path.insert(0, CODE[k])
FAIL = 1e-6
YGRID = (0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.125, 0.15, 0.175, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8, 0.9)
PGRID = (1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7)


def ul(k):
    return 0.5 * chi2.ppf(0.9, 2 * (k + 1))


def lo_(k):
    return 0.5 * chi2.ppf(0.1, 2 * k) if k else 0.0


def curve(est, bad, nt, V=None):
    """est: score (lower = better, inf = rejected); bad = 1 - F; nt attempts (may be fractional: restart); V total
    volume of all attempts (None if unknown)"""
    est = np.asarray(est, float); bad = np.clip(np.asarray(bad, float), 0, None)
    fin = np.isfinite(est); est, bad = est[fin], bad[fin]
    o = np.argsort(est, kind='stable'); b = bad[o]; e = est[o]
    cs = np.cumsum(b); kk = np.cumsum(b > FAIL)
    n_acc = len(e)
    r = dict(n_total=float(nt), n_acc=int(n_acc), Ymax=n_acc / nt if nt else 0.0, k_all=int(kk[-1]) if n_acc else 0,
             V_total=V, points=[], y_at_p=[])
    def pt(n):
        k = int(kk[n - 1])
        return dict(Y=n / nt, n=int(n), k=k, P=float(cs[n - 1] / n), P_lo=float(lo_(k) / n), P_hi=float(ul(k) / n),
                    cut=float(e[n - 1]), qr=(V / n) if V else None)
    for Y in YGRID:
        n = int(np.ceil(Y * nt - 1e-9))
        if 0 < n <= n_acc:
            r['points'].append(pt(n))
    if n_acc:
        r['points'].append(dict(pt(n_acc), at='Ymax'))
        Pm = cs / np.arange(1, n_acc + 1)
        for t in PGRID:
            ok = np.flatnonzero(Pm <= t)
            if len(ok):
                r['y_at_p'].append(dict(pt(ok[-1] + 1), target=t))
    return r


def stems_of(globs, suffix='.engine.json'):
    out = []
    for g in globs:
        for f in sorted(glob.glob(g if g.endswith(suffix) else g + suffix)):
            out.append(f[:-len(suffix)])
    return sorted(set(out))


def noise_of(stem):
    return os.path.basename(stem).split('.')[1]


# ------------------------------------------------------------------------------------------------ set 3b compact
def fam_compact(stems):
    sys.path.insert(0, CODE['r2i'])
    import r2i_table as T
    noise = noise_of(stems[0])
    ch = []
    for st in stems:
        c = {'tag': st, 'out': st}
        r = T.load_chunk(c, noise)
        if 'pass_rec' not in r:
            print('no C stage for', st); continue
        ch.append(r)
    nt = sum(r['n_total'] for r in ch)
    arms = {}
    hasG = all('grow_prod' in r and 'grow_rec' in r for r in ch)
    hasD = all('pass_D' in r for r in ch)
    spec = [('pass:prod', ('pass', ''), False), ('pass:C', ('pass', 'C'), False)]
    if hasD:
        spec.append(('pass:CD', ('pass', 'CD'), False))
    if hasG:
        spec += [('grow:prod', ('grow', ''), True), ('grow:ZM+C', ('grow', 'CA'), True)]
    for name, arm, growth in spec:
        s, b, _ = T.arm_arrays(ch, arm)
        Vn = T.volume(ch, arm[1] + 'R', growth, noise, 1)        # restart bookkeeping: V per accepted state * n_acc
        arms[name] = curve(s, b, nt, Vn)
    return dict(n_chunks=len(ch), n_total=nt, arms=arms,
                note='B circuit (rx PIR), C v3 on the pass, ZM growth decoder, restart bookkeeping in V')


# ------------------------------------------------------------------------------------------------ set 3b deep
INF = 1e300
LN10 = np.log(10.0)
GROWTH_QR = {'SI1000': 2285.909090909091, 'SD6': 2282.5}
_D7 = int(os.environ.get('STACK_GROWTH_D', '15'))
GROWTH_QR = {k: v * (2 * _D7 * _D7 - 1) / 449.0 for k, v in GROWTH_QR.items()}
GROWTH_QR = {k: v + float(os.environ.get('STACK_GROWTH_EXTRA_QR', '0') or 0) for k, v in GROWTH_QR.items()}   # R10A2: pre-round volume


def _wdec(W):
    W = np.where(np.isfinite(W), W, INF)
    pred = (W[:, 1] < W[:, 0]).astype(np.uint8)
    lo, hi = W.min(axis=1), W.max(axis=1)
    gap = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
    return pred, gap


def _zm(WpZ, WtZ, F, FZt):
    """A's ZM as R2M's ana.zm: per-class min of the production joint-matching and ZT weights"""
    pZp, _ = _wdec(WpZ)
    pZt, _ = _wdec(WtZ)
    pZm, gZm = _wdec(np.minimum(np.where(np.isfinite(WpZ), WpZ, INF), np.where(np.isfinite(WtZ), WtZ, INF)))
    FZm = np.where(pZm == pZp, F, np.where(pZm == pZt, FZt, np.nan))
    assert not np.isnan(FZm).any()
    return gZm, FZm


def fam_deep(stems):
    """R2M's loaders (ana.load_ng, ana.load_g) with C' = C v3 kept when its total estimate is below 1e-2"""
    CAP = 1e-2
    S = {k: [] for k in ('pp', 'pc', 'p4', 'gp', 'gc')}
    nt = 0; ncat = 0; npp = 0; V = dict(prod=0.0, C=0.0); haveV = True
    for st in stems:
        n = int(json.load(open(st + '.engine.json'))['agg']['shots']); nt += n
        z = np.load(sorted(glob.glob(st + '.jsonl.q*.npz'))[0])
        ep = 0.75 * z['pwX'] + z['pwZ']; bp = 1 - z['F']
        S['pp'].append((ep, bp))
        c = np.load(st + '.cand.npz')
        if 'idx_rec' in c.files and len(c['idx_rec']):
            er = 0.75 * c['pwX'] + c['pwZ'] + c['est_cat']; br = 1 - c['F']; kk = er < CAP
            er, br = er[kk], br[kk]
        else:
            er = br = np.zeros(0)
        S['pc'].append((np.r_[ep, er], np.r_[bp, br]))
        if os.path.exists(st + '.p5.npz'):
            p = np.load(st + '.p5.npz')
            em = 0.75 * p['pwX4'] + np.maximum(p['pwZ3'], p['pwZ4']) + p['est_cat4']; mm = p['in4'].astype(bool) & (em < CAP)
            S['p4'].append((np.r_[ep, em[mm]], np.r_[bp, 1 - p['F4'][mm]]))
            if os.path.exists(st + '.dport.npz'):          # D on the production shots with est >= theta (R2M's dport.py)
                dz = np.load(st + '.dport.npz')
                eD, bD = ep.copy(), bp.copy()
                eD[dz['sel']] = dz['estD']; bD[dz['sel']] = 1 - dz['FD']
                S.setdefault('p4d', []).append((np.r_[eD, em[mm]], np.r_[bD, 1 - p['F4'][mm]]))
        if os.path.exists(st + '.g3m.npz'):
            gz = np.load(st + '.g3m.npz')
            F = gz['F']; sp = -np.minimum(gz['gX'], gz['gZ'])
            gZm, FZm = _zm(gz['WpZ'], gz['WtZ'], F, gz['FZt'])
            sm = -np.minimum(gz['gX'], gZm)
            if 'r_F' in gz.files and len(gz['r_F']):
                kr = (0.75 * gz['r_pwX'] + gz['r_pwZ'] + gz['r_est_cat']) < CAP
                gC = -10 * np.log10(np.maximum(gz['r_est_cat'] + 0.75 * gz['r_pwX'], 1e-300))
                rgZm, rFZm = _zm(gz['r_WpZ'], gz['r_WtZ'], gz['r_F'], gz['r_FZt'])
                rsm = -np.minimum(np.minimum(gz['r_gX'], rgZm), gC)
                sm2, b2 = np.r_[sm, rsm[kr]], np.r_[1 - FZm, (1 - rFZm)[kr]]
                ncat += int(kr.sum())
            else:
                sm2, b2 = sm, 1 - FZm
            S['gp'].append((sp, 1 - F)); S['gc'].append((sm2, b2)); npp += len(F)
        if os.path.exists(st + '.r2iV.json'):
            v = json.load(open(st + '.r2iV.json'))
            V['prod'] += v['V_ab'] + v['V_rows_tl2']; V['C'] += v['V_ab'] + v['V_rows_full']
        else:
            haveV = False
    cat = lambda L: (np.concatenate([a for a, _ in L]), np.concatenate([b for _, b in L]))
    VG = GROWTH_QR[noise_of(stems[0])]
    arms = {'pass:prod': curve(*cat(S['pp']), nt, V['prod'] if haveV else None),
            "pass:C'": curve(*cat(S['pc']), nt, V['C'] if haveV else None)}
    if len(S['p4']) == len(stems):
        arms['pass:P4m'] = curve(*cat(S['p4']), nt, V['C'] if haveV else None)
    if len(S.get('p4d', [])) == len(stems):
        arms['pass:P4m+D'] = curve(*cat(S['p4d']), nt, V['C'] if haveV else None)
    if len(S['gp']) == len(stems):
        arms['grow:prod'] = curve(*cat(S['gp']), nt, (V['prod'] + VG * npp) if haveV else None)
        arms["grow:ZM+C'"] = curve(*cat(S['gc']), nt, (V['C'] + VG * (npp + ncat)) if haveV else None)
    return dict(n_chunks=len(stems), n_total=nt, arms=arms, note="B circuit (rx PIR), C' (or P4m) on the pass, ZM + C' growth")


# ------------------------------------------------------------------------------------------------ set 3a
def fam_s3a(stems):
    import subprocess
    CAP5 = 0.02
    L = {k: [] for k in ('pe', 'pb', 'pq', 'ce', 'cb', 'cq', 'xe', 'xb', 'xq')}
    nt = nrows = nquiet = 0; engs = []; p5 = True
    for st in stems:
        z = np.load(sorted(glob.glob(st + '.jsonl.q*.npz'))[0]); c = np.load(st + '.cand.npz')
        n = int(json.load(open(st + '.engine.json'))['agg']['shots'])
        assert len(z['F']) == int(c['n_ok'])
        L['pe'].append(0.75 * z['pwX'] + z['pwZ']); L['pb'].append(1 - z['F']); L['pq'].append(c['quiet_ok'].astype(bool))
        if 'idx_rec' in c.files and len(c['idx_rec']):
            L['ce'].append(0.75 * c['pwX'] + c['pwZ'] + c['est_cat']); L['cb'].append(1 - c['F']); L['cq'].append(c['quiet_rec'].astype(bool))
            if os.path.exists(st + '.rs5.npz') and os.path.exists(st + '.xw.npz'):
                r = np.load(st + '.rs5.npz'); x = np.load(st + '.xw.npz')
                e5c = r['est_cat5'] if 'est_cat5' in r.files else r['est_cat']
                k5 = e5c < CAP5
                ex = 0.75 * x['pwXW'] + c['pwZ'] + e5c
                L['xe'].append(ex[k5]); L['xb'].append(1 - c['F'][k5]); L['xq'].append(c['quiet_rec'][k5].astype(bool))
            else:
                p5 = False
        nt += n; nrows += int(c['n_rows']); nquiet += int(c['n_quiet']); engs.append(st + '.engine.json')
    cat = lambda k, dt=float: np.concatenate(L[k]).astype(dt) if L[k] else np.zeros(0, dt)
    pe, pb, pq = cat('pe'), cat('pb'), cat('pq', bool)
    ce, cb, cq = cat('ce'), cat('cb'), cat('cq', bool)
    xe, xb, xq = cat('xe'), cat('xb'), cat('xq', bool)
    pqu = nquiet / nrows
    st0 = os.path.basename(stems[0]).split('.')
    nm = '%s_%s_%s.pir' % (st0[0], st0[1], '.'.join(st0[2:-1]))
    cands = [os.environ.get('STACK_PIR') or '', CODE['pir'] + '/' + nm, os.path.join(os.path.dirname(stems[0]), 'pir_' + st0[-1], nm),
             QROOT + '/data/R2J_steane/pir/' + nm]
    pir = next((c for c in cands if c and os.path.exists(c)), cands[1])
    try:
        v = json.loads(subprocess.run([sys.executable, CODE['r2j'] + '/vol3.py', pir] + engs, capture_output=True, text=True).stdout)
        V = v['V_attempt'] * nt; VA3 = (pqu * v['V_attempt'] + (1 - pqu) * v['V_restart']) * nt
    except Exception as e:
        print('vol3 failed', repr(e)[:200]); V = VA3 = None
    arms = {'PROD': curve(pe, pb, nt, V), 'CAND': curve(np.r_[pe, ce], np.r_[pb, cb], nt, V),
            'CAND+A3': curve(np.r_[pe[pq], ce[cq]], np.r_[pb[pq], cb[cq]], nt * pqu, VA3)}
    if p5 and L['xe']:
        arms['P5X+A3'] = curve(np.r_[pe[pq], xe[xq]], np.r_[pb[pq], xb[xq]], nt * pqu, VA3)
        arms['P5X'] = curve(np.r_[pe, xe], np.r_[pb, xb], nt, V)
    return dict(n_chunks=len(stems), n_total=nt, p_quiet=pqu, arms=arms, note='A3 attempts = n_total * P(quiet preparation)')


# ------------------------------------------------------------------------------------------------ set 2b
def s2k_load(stems):
    """R2K's pass_eval.load for chunk stems (no ':'-joined specs, which break on Windows drive letters)"""
    out = dict(prod=[], cat=[], nt=0, Vp=0.0, Vc=0.0, Ve=0.0, files=[])
    for stem in stems:
        fprod, fcat, fvol = stem + '.jsonl.bb6.npz', stem + '.kcat.npz', stem + '.kvol.json'
        zp = np.load(fprod)
        nt = int(json.load(open(stem + '.engine.json'))['agg']['shots'])
        e = 0.75 * np.minimum(zp['pwX'], .5) + np.minimum(zp['pwZ'], .5)
        w = np.maximum(zp['wX'].min(axis=1), zp['wZ'].min(axis=1))
        out['prod'].append(dict(e=e, w=w, bad=1 - zp['F'], idx=zp['idx'], chunk=len(out['files'])))
        if os.path.exists(fcat):
            zc = np.load(fcat)
            if 'idx_rec' in zc.files:
                ec = 0.75 * np.minimum(zc['pwX'], .5) + np.minimum(zc['pwZ'], .5) + zc['est_cat']
                wc = np.maximum(zc['wX'].min(axis=1), zc['wZ'].min(axis=1))
                fe = fvol[:-5] + '.earlyE.npy'
                early = np.load(fe)[zc['idx_rec']] if os.path.exists(fe) else np.zeros(len(ec), bool)
                out['cat'].append(dict(e=ec, w=wc, bad=1 - zc['F'], early=early, chunk=len(out['files'])))
        if os.path.exists(fvol) and out['Vp'] is not None:
            v = json.load(open(fvol))
            out['Vp'] += nt * v['EV_rounds_prod']; out['Vc'] += nt * v['EV_rounds_cat']; out['Ve'] += nt * v['EV_rounds_catE']
        else:
            out['Vp'] = out['Vc'] = out['Ve'] = None
        out['nt'] += nt
        out['files'].append(os.path.basename(stem))
    return out


def fam_s2k(stems):
    import pass_eval as PE
    d = s2k_load(stems)
    E, bad = PE.rules(d)
    nt = d['nt']
    arms = {'pass:prod': curve(E['prod'], bad, nt, d['Vp']), 'pass:catEW30': curve(E['catEW30'], bad, nt, d['Ve'])}
    hf = []
    for s in stems:
        f = os.path.join(os.path.dirname(os.path.dirname(s)), 'ho', os.path.basename(s) + '.npz')
        if os.path.exists(f):
            hf.append(f)
    if hf and len(hf) == len(stems):
        sys.path.insert(0, CODE['b'])
        import summ as B
        o, ntb, vh, meta = B.collect(hf)
        Vp = d['Vp']
        arms['ho:better'] = curve(o['better_est'], 1 - np.nan_to_num(o['better_F'], nan=1.0), ntb, (Vp + vh['better']) if Vp else None)
        arms['ho:jointX'] = curve(B.jx_est(o, 20.0), 1 - np.nan_to_num(o['jx_F'], nan=1.0), ntb, (Vp + vh['joint']) if Vp else None)
    return dict(n_chunks=len(stems), n_total=nt, arms=arms,
                note='pass volume kvol EV_rounds (qubit-rounds); hand-off = fixed Z order, W = 20 on both sectors')


FAM = {'compact': fam_compact, 'deep': fam_deep, 's3a': fam_s3a, 's2k': fam_s2k}


def main():
    fam, out = sys.argv[1], sys.argv[2]
    stems = stems_of(sys.argv[3:])
    if not stems:
        raise SystemExit('no chunks for ' + ' '.join(sys.argv[3:]))
    res = FAM[fam](stems)
    res.update(family=fam, chunks=[os.path.basename(s) for s in stems])
    json.dump(res, open(out, 'w'), indent=1, default=float)
    print('%s: %d chunks, %d attempts' % (fam, res['n_chunks'], res['n_total']))
    for name, a in res['arms'].items():
        y5 = [q for q in a['y_at_p'] if q['target'] == 1e-5]
        print('  %-12s Ymax %.4f k_all %d | Y@P=1e-5 %s | %s' % (
            name, a['Ymax'], a['k_all'], ('%.4f (k%d)' % (y5[0]['Y'], y5[0]['k'])) if y5 else '-',
            ' '.join('P@%.3g %.1e(k%d)' % (q['Y'], q['P'], q['k']) for q in a['points'] if q['Y'] in (0.1, 0.2, 0.3) or q.get('at'))))


if __name__ == '__main__':
    main()
