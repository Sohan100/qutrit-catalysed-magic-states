"""R5K set-2 harvest: per (design, noise, p) the pass alone and the hand-off with the adopted rule (agent R5K).

    python3 set2h.py <out.json> [--designs s2k,s2qj] [--noise SI1000,SD6] [--p 0.001,0.0005,0.0003,0.0001] [--r5c <dir>]
--r5c also writes one file per point in R5C's harvest format (adopted = (pass arm, hand-off arm), nogrowth = pass alone,
growth = hand-off with the ref:Z2G arms), so R5C's code/merge.py can take set 2 from here.

Pass alone: s2k with R4V's points.py s2k loaders (R2K pass decode, kvol volume), arms pass:prod and pass:catEW30
(adopted); s2qj rebuilt per shot as R4S's s_pool.py, arms PROD, PROD_W30, PROD_A3, PROD_W30_A3 (adopted).
Hand-off: R5H's summ_r5h.py load and rules (K0 = label check + Z2G, K1 = one cat-row mechanism + Z2G) on the
run_r5h.py outputs of the adopted variant, W = 20 adopted (W = 30 kept), safe pairs of R4H, s2qj also with A3:
  s2k SI1000  1e-3: U5 (UC, r 5, K0)    <= 5e-4: UC, r 6, K1      s2k SD6: Z2G (run_r4h.py outputs, rule K0)
  s2qj SI1000: UC, r 6, K1 (A3)        s2qj SD6: direct readout, r 6, K1 (A3)
The superseded Z2G hand-off is kept as a reference arm (ref:Z2G_W20) where its outputs exist.
Counts: failures 1 - F > 1e-6 from the exact engine record and the exact stim continuation (field F_jz), P(cut) = sum
(1 - F) / n_acc, 90% Poisson limits from dmc_lib (scaled by the mean infidelity of the failures).  Y@P: the largest
yield whose running mean P is at most P.  Next to every counted P the decoder estimate P_est = running mean of
min(est, 1) over the accepted shots up to the cut (R5H's convention), and Y@P_est, the largest yield with P_est <= P
(model, for P below the counting resolution).  Y@P_hi: the largest yield whose 90% upper limit is at most P (what the
counts alone resolve).  Volume (R5H's rule, qubit-rounds): V_total = N_total EV_pass + n_passOK (V_main + r V_cat) / TPR,
V/out = V_total / n at each cut; EV_pass from kvol.json (s2k, EV_rounds_prod; B's chunks take the mean of the point)
or vol2.npz (s2qj, EV_prod; A3: attempts N P(quiet), volume N P(quiet) EV_A3_prod + V_handoff x quiet fraction)."""
import glob, json, os, re, sys, time
import numpy as np
ROOTS = ('@QCAT_ROOT@', os.path.expanduser('~/mnt/qcat'))
QROOT = next((r for r in ROOTS if os.path.isdir(r + '/data')), '@QCAT_ROOT@')
DATA = QROOT + '/data'
R5C = DATA + '/R5C_campaign'
K = DATA + '/R5K_set2swap'
sys.path.insert(0, QROOT + '/root/tmp/claude-0/scratch/c25/dmc')
sys.path.insert(0, DATA + '/R4V_verify/stack')
sys.path.insert(0, DATA + '/R5H_handoff2/code3')
from dmc_lib import Point, ul  # noqa: E402
import summ_r5h as SR  # noqa: E402

FAIL = 1e-6
YGRID = (0.001, 0.002, 0.003, 0.005, 0.007, 0.01, 0.015, 0.02, 0.03, 0.05, 0.075, 0.1, 0.15, 0.2, 0.25, 0.3, 0.4, 0.5,
         0.6, 0.7, 0.8, 0.9)
PGRID = (1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7)
PS = ('0.001', '0.0005', '0.0003', '0.0001')
SET = {'s2k': '2b', 's2qj': '2a'}
SAFE = {nz: DATA + '/R4H_handoff/code/full_safe_pairs_%s.json' % nz for nz in ('SI1000', 'SD6')}
# adopted hand-off: (file tag r<r>[uc], rule, A3)
ADOPT = {('s2k', 'SI1000', '0.001'): ('r5uc', 'K0', False), ('s2k', 'SI1000', '0.0005'): ('r6uc', 'K1', False),
         ('s2k', 'SI1000', '0.0003'): ('r6uc', 'K1', False), ('s2k', 'SI1000', '0.0001'): ('r6uc', 'K1', False),
         ('s2qj', 'SI1000', '0.001'): ('r6uc', 'K1', True), ('s2qj', 'SI1000', '0.0005'): ('r6uc', 'K1', True),
         ('s2qj', 'SI1000', '0.0003'): ('r6uc', 'K1', True), ('s2qj', 'SI1000', '0.0001'): ('r6uc', 'K1', True),
         ('s2qj', 'SD6', '0.001'): ('r6', 'K1', True), ('s2qj', 'SD6', '0.0005'): ('r6', 'K1', True),
         ('s2qj', 'SD6', '0.0003'): ('r6', 'K1', True), ('s2qj', 'SD6', '0.0001'): ('r6', 'K1', True)}
# R5H's laptop outputs of the adopted variant on the campaign's reused pass chunks
R5H_OUT = DATA + '/R5H_handoff2/out'
R5H_DONE = {('s2k', 'SI1000', '0.001'): ['s2k.SI1000.0.001.s54201.r5uc.h74171.npz', 's2k.SI1000.0.001.s54202.r5uc.h74172.npz',
                                         's2k.SI1000.0.001.s42001.r5uc.h74173.npz'],
            ('s2k', 'SI1000', '0.0005'): ['s2k.SI1000.0.0005.s54221.r6uc.h74301.npz']}
PASS_DIRS = lambda d, nz, p: ['%s/%s_%s_%s/ch' % (R5C, d, nz, p), DATA + '/R2K_set2b/ch', DATA + '/B_handoff2/heldout',
                              DATA + '/R4S_set2a/ho']


def summary(est, bad, nt, V=None):
    """counted P(Y) points (dmc_lib) with the decoder estimate next to each, Y@P (counted, decoder, 90% UL)"""
    est = np.asarray(est, float); bad = np.asarray(bad, float)
    pt = Point(est, bad, max(int(round(nt)), 1)); pt.n_total = float(nt)
    n_acc = len(pt.est)
    al = pt.all()
    r = dict(n_total=float(nt), n_acc=int(n_acc), Ymax=(n_acc / nt) if nt else 0.0, k_all=int(al['k']) if al else 0,
             V_total=V, unit='qubit-rounds', points=[], y_at_p=[], y_at_p_est=[], y_at_p_ul=[])
    if not n_acc:
        return r
    e1 = np.minimum(pt.est, 1.0)
    cme = np.cumsum(e1) / np.arange(1, n_acc + 1)
    Pm = pt.cs[1:] / np.arange(1, n_acc + 1)
    kk = pt.ck[1:]
    mb = np.where(kk > 0, pt.cs[1:] / np.maximum(kk, 1), 1.0)
    Phi = ul(kk) * mb / np.arange(1, n_acc + 1)

    def row(n, **kw):
        q = pt.at_n(n)
        d = dict(Y=n / nt, n=int(n), k=int(q['k']), P=float(q['P']), P_lo=float(q['P_lo']), P_hi=float(q['P_hi']),
                 P_est=float(cme[n - 1]), cut=float(q['cut']), V_per_out=(V / n) if V else None)
        d.update(kw)
        return d
    for Y in YGRID:
        n = int(np.ceil(Y * nt - 1e-9))
        if 0 < n <= n_acc:
            r['points'].append(row(n, at=Y))
    r['points'].append(row(n_acc, at='Ymax'))
    for t in PGRID:
        ok = np.flatnonzero(Pm <= t)
        if len(ok):
            r['y_at_p'].append(row(int(ok[-1]) + 1, target=t))
        ok = np.flatnonzero(cme <= t)
        r['y_at_p_est'].append(row(int(ok[-1]) + 1, target=t) if len(ok) else dict(target=t, Y=0.0, n=0))
        ok = np.flatnonzero(Phi <= t)
        r['y_at_p_ul'].append(row(int(ok[-1]) + 1, target=t) if len(ok) else dict(target=t, Y=0.0, n=0))
    fo = np.flatnonzero(pt.bad > FAIL)
    r['fail_est'] = [float(pt.est[i]) for i in fo[:12]]
    return r


# ---------------------------------------------------------------------------------------------------- pass alone
def s2k_pass(nz, p):
    import points as PT
    fr = [f[:-12] for f in sorted(glob.glob('%s/s2k_%s_%s/ch/s2k.%s.%s.s*.engine.json' % (R5C, nz, p, nz, p)))]
    fr = [s for s in fr if all(os.path.exists(s + x) for x in ('.kcat.npz', '.kvol.json', '.jsonl.bb6.npz'))]
    ru = [f[:-12] for f in sorted(glob.glob('%s/R2K_set2b/ch/s2k.%s.%s.s5*.engine.json' % (DATA, nz, p)))]
    ru = [s for s in ru if os.path.exists(s + '.kcat.npz') and os.path.exists(s + '.kvol.json')]
    if not fr and not ru:
        return None
    PT.curve = lambda est, bad, nt, V=None: summary(est, bad, nt, V)
    try:
        r = PT.FAM['s2k'](fr + ru)
    except Exception:
        import traceback
        return dict(error=traceback.format_exc()[-2000:], fresh=[os.path.basename(s) for s in fr])
    return dict(n_chunks=r['n_chunks'], n_total=r['n_total'], fresh=[os.path.basename(s) for s in fr],
                reuse=[os.path.basename(s) for s in ru], adopted='pass:catEW30',
                arms={k: v for k, v in r['arms'].items() if k.startswith('pass')})


def s2qj_pass(nz, p):
    fr = [f[:-11] for f in sorted(glob.glob('%s/s2qj_%s_%s/ch/s2qj.%s.%s.s*.eval2.json' % (R5C, nz, p, nz, p)))]
    ru = [f[:-11] for f in sorted(glob.glob('%s/R4S_set2a/ho/s2qj.%s.%s.s*.eval2.json' % (DATA, nz, p)))]
    st = [s for s in fr + ru if os.path.exists(s + '.bb6.npz') and os.path.exists(s + '.vol2.npz')]
    if not st:
        return None
    E0, W, B, Q = [], [], [], []
    N = Nq = 0.0; V = dict(prod=0.0, A3=0.0)
    for s in st:
        z = np.load(s + '.bb6.npz'); v = np.load(s + '.vol2.npz')
        n = int(v['n_total']); pq = float(v['p_quiet'])
        E0.append(0.75 * np.minimum(z['pwX'], 0.5) + np.minimum(z['pwZ'], 0.5))
        W.append(np.maximum(z['wX'].min(axis=1), z['wZ'].min(axis=1))); B.append(1 - z['F'])
        Q.append(v['quiet'][z['idx']].astype(bool))
        N += n; Nq += n * pq; V['prod'] += n * float(v['EV_prod']); V['A3'] += n * pq * float(v['EV_A3_prod'])
    e0, w, b, q = np.concatenate(E0), np.concatenate(W), np.concatenate(B), np.concatenate(Q)
    arms = {}
    for nm, lim, a3 in (('PROD', 20, False), ('PROD_W30', 30, False), ('PROD_A3', 20, True), ('PROD_W30_A3', 30, True)):
        est = np.where(w <= lim, e0, np.inf)
        arms[nm] = summary(np.where(q, est, np.inf), b, Nq, V['A3']) if a3 else summary(est, b, N, V['prod'])
    return dict(n_chunks=len(st), n_total=N, p_quiet=Nq / N if N else None, adopted='PROD_W30_A3',
                fresh=[os.path.basename(s) for s in st if s in fr], reuse=[os.path.basename(s) for s in st if s in ru],
                arms=arms)


# ------------------------------------------------------------------------------------------------------ hand-off
def chunk_of(f):
    return '.'.join(os.path.basename(f).split('.')[:5])


def window_of(f):
    m = re.search(r'\.w(\d+)_(\d+)\.', os.path.basename(f))
    return (int(m.group(1)), int(m.group(2))) if m else None


def pass_stem(d, nz, p, chunk):
    for D in PASS_DIRS(d, nz, p):
        if os.path.exists('%s/%s.engine.json' % (D, chunk)):
            return '%s/%s' % (D, chunk)
    return None


def pick(files):
    """one hand-off per attempt range: a whole-chunk file, else non-overlapping windows (first found wins)"""
    by = {}
    for f in files:
        by.setdefault(chunk_of(f), []).append(f)
    out, dropped = [], []
    for c, fs in sorted(by.items()):
        whole = [f for f in fs if window_of(f) is None]
        if whole:
            out.append(whole[0]); dropped += [f for f in fs if f != whole[0]]
            continue
        taken = []
        for f in sorted(fs, key=lambda x: window_of(x)):
            a0, a1 = window_of(f)
            if any(a0 < b1 and b0 < a1 for b0, b1 in taken):
                dropped.append(f); continue
            taken.append((a0, a1)); out.append(f)
    return out, dropped


def adopted_files(d, nz, p):
    tag = ADOPT[(d, nz, p)][0]
    pat = '%s.%s.%s.s*.%s.h*.npz' % (d, nz, p, tag)
    fs = sorted(glob.glob('%s/ho/%s_%s_%s/%s' % (K, d, nz, p, pat))) + \
        sorted(glob.glob('%s/ho/%s_%s_%s/%s' % (K, d, nz, p, pat.replace('.s*.', '.s*.w*.'))))
    fs += ['%s/%s' % (R5H_OUT, x) for x in R5H_DONE.get((d, nz, p), []) if os.path.exists('%s/%s' % (R5H_OUT, x))]
    fs = sorted(set(f for f in fs if not f.endswith('.tmp.npz')))
    return pick(fs)


def z2g_files(d, nz, p):
    """run_r4h.py outputs (Z2G): campaign z2g folder, plus R4H's held-out hand-offs on R2K and B chunks (s2k)"""
    fs = sorted(glob.glob('%s/%s_%s_%s/z2g/%s.%s.%s.s*.h*.npz' % (R5C, d, nz, p, d, nz, p)))
    if d == 's2k':
        fs += sorted(glob.glob('%s/R4H_handoff/out/s2k.%s.%s.s5*.h*.npz' % (DATA, nz, p)))
        fs += sorted(glob.glob('%s/R4H_handoff/out/s2k.%s.%s.s4*.h*.npz' % (DATA, nz, p)))
    seen, out = set(), []
    for f in fs:
        c = chunk_of(f)
        if c not in seen and not f.endswith('.tmp.npz'):
            seen.add(c); out.append(f)
    return out


def ho_arms(d, nz, p, files, rules_w, a3, prefix):
    o, nt, vh, fs, rr = SR.load(files)
    safe = SR.safe_set(SAFE[nz], fs)
    # pass volume per attempt of each source chunk
    Vp = 0.0; VpA3 = 0.0; NA3 = 0.0; okV = True; ev_known = []; n_unknown = 0
    quiet = np.ones(len(o['shot']), bool)
    chunk = o['chunk']
    per = []
    for ci, f in enumerate(files):
        z = np.load(f)
        n = int(z['n_total'])
        st = pass_stem(d, nz, p, chunk_of(f))
        per.append(dict(file=os.path.basename(f), n_total=n, pass_ok=int(len(z['shot'])), stem=st and os.path.basename(st)))
        if d == 's2k':
            kv = (st + '.kvol.json') if st else None
            if kv and os.path.exists(kv):
                ev = json.load(open(kv))['EV_rounds_prod']; Vp += n * ev; ev_known.append(ev)
            else:
                n_unknown += n
        else:
            v2 = (st + '.vol2.npz') if st else None
            if v2 and os.path.exists(v2):
                V = np.load(v2)
                pq = float(V['p_quiet'])
                Vp += n * float(V['EV_prod']); VpA3 += n * pq * float(V['EV_A3_prod']); NA3 += n * pq
                quiet[chunk == ci] = V['quiet'][z['idx']].astype(bool)
            else:
                okV = False
    if d == 's2k' and n_unknown:
        if ev_known:
            Vp += n_unknown * float(np.mean(ev_known))
        else:
            okV = False
    arms = {}
    frac = None
    for W in rules_w:
        R, fr = SR.rules(o, W, safe)
        if W == 20.0:
            frac = fr
        for name in ('K0', 'K1'):
            est, bad = R[name]
            arms['%s:%s_W%d' % (prefix, name, W)] = summary(est, bad, nt, (Vp + vh) if okV else None)
            if a3 and okV:
                fq = float(quiet.mean()) if len(quiet) else 1.0
                arms['%s:%s_W%d_A3' % (prefix, name, W)] = summary(np.where(quiet, est, np.inf), bad, NA3, VpA3 + vh * fq)
    return dict(n_files=len(files), N_total=nt, n_pass_ok=int(len(o['shot'])), r=rr, n_safe=len(safe), frac_W20=frac,
                V_handoff=vh, EV_pass=(Vp / nt) if (okV and nt) else None, files=per, arms=arms)


def point(d, nz, p):
    out = dict(design=d, set=SET[d], noise=nz, p=p, time=time.strftime('%Y-%m-%d %H:%M:%S'))
    out['pass'] = s2k_pass(nz, p) if d == 's2k' else s2qj_pass(nz, p)
    if (d, nz, p) in ADOPT:
        tag, rule, a3 = ADOPT[(d, nz, p)]
        files, dropped = adopted_files(d, nz, p)
        out['adopted'] = dict(handoff='%s, rule %s, W 20%s' % (tag, rule, ', A3' if a3 else ''),
                              arm='ho:%s_W20%s' % (rule, '_A3' if a3 else ''), pass_arm=('pass:catEW30' if d == 's2k' else 'PROD_W30_A3'))
        out['handoff'] = ho_arms(d, nz, p, files, (20.0, 30.0), a3, 'ho') if files else None
        if out['handoff'] is not None:
            out['handoff']['dropped'] = [os.path.basename(f) for f in dropped]
        zf = z2g_files(d, nz, p)
        out['ref_Z2G'] = ho_arms(d, nz, p, zf, (20.0,), a3, 'ref') if zf else None
        if out['ref_Z2G']:
            out['ref_Z2G']['arms'] = {k.replace(':K0_', ':Z2G_'): v for k, v in out['ref_Z2G']['arms'].items() if ':K0_' in k}
    else:          # s2k SD6: Z2G unchanged
        zf = z2g_files(d, nz, p)
        out['adopted'] = dict(handoff='Z2G (run_r4h.py), W 20', arm='ho:K0_W20', pass_arm='pass:catEW30')
        out['handoff'] = ho_arms(d, nz, p, zf, (20.0, 30.0), False, 'ho') if zf else None
        if out['handoff']:
            out['handoff']['arms'] = {k: v for k, v in out['handoff']['arms'].items() if ':K0_' in k}
    return out


def fmt_arm(a, P=1e-5):
    if not a:
        return '-'
    yp = {x['target']: x for x in a['y_at_p']}.get(P)
    ye = {x['target']: x for x in a['y_at_p_est']}.get(P)
    return 'n %d Ymax %.4f k %d | Y@P=%g %s | Y@Pest %s | V/out %s' % (
        a['n_acc'], a['Ymax'], a['k_all'], P, ('%.4f (k %d, P_hi %.1e, P_est %.1e)' % (yp['Y'], yp['k'], yp['P_hi'], yp['P_est'])) if yp else '-',
        ('%.4f' % ye['Y']) if ye else '-', ('%.3g' % a['points'][-1]['V_per_out']) if a['points'] and a['points'][-1].get('V_per_out') else '-')


def main():
    a = sys.argv[1:]
    out = a[0]
    ds = a[a.index('--designs') + 1].split(',') if '--designs' in a else ['s2k', 's2qj']
    nzs = a[a.index('--noise') + 1].split(',') if '--noise' in a else ['SI1000', 'SD6']
    ps = a[a.index('--p') + 1].split(',') if '--p' in a else list(PS)
    res = {}
    t0 = time.time()
    for d in ds:
        for nz in nzs:
            for p in ps:
                r = point(d, nz, p)
                if not (r['pass'] or r['handoff']):
                    continue
                key = '%s.%s.%s' % (d, nz, p)
                res[key] = r
                pa = r['pass']['arms'].get(r['adopted']['pass_arm']) if r['pass'] and 'arms' in r['pass'] else None
                ha = r['handoff']['arms'].get(r['adopted']['arm']) if r['handoff'] else None
                print('== %s  pass %s chunks: %s' % (key, r['pass'] and r['pass'].get('n_chunks'), fmt_arm(pa)))
                print('   hand-off %s (%s files): %s' % (r['adopted']['handoff'], r['handoff'] and r['handoff']['n_files'], fmt_arm(ha)))
                if r.get('ref_Z2G'):
                    print('   ref Z2G (%d files): %s' % (r['ref_Z2G']['n_files'], fmt_arm(r['ref_Z2G']['arms'].get('ref:Z2G_W20%s' % ('_A3' if d == 's2qj' else '')))))
    meta = dict(time=time.strftime('%Y-%m-%d %H:%M:%S'), seconds=time.time() - t0, doc=__doc__)
    json.dump(dict(meta=meta, points=res), open(out, 'w'), indent=0, default=float)
    if '--r5c' in a:            # per-point files in R5C's harvest format, for R5C's merge.py (nogrowth = pass, growth = hand-off)
        od = a[a.index('--r5c') + 1]
        os.makedirs(od, exist_ok=True)
        for key, r in res.items():
            ho = dict(r['handoff']) if r['handoff'] else None
            if ho is not None and r.get('ref_Z2G'):
                ho['arms'] = dict(ho['arms'], **r['ref_Z2G']['arms'])
            x = dict(design=r['design'], set=r['set'], noise=r['noise'], p=r['p'], time=r['time'],
                     adopted=(r['adopted']['pass_arm'], r['adopted']['arm']), adopted_handoff=r['adopted']['handoff'],
                     nogrowth=dict(r['pass'], n_total=r['pass'].get('n_total')) if r['pass'] else None,
                     growth=(dict(ho, n_total=ho['N_total'], n_chunks=ho['n_files'], frac_W20=ho.get('frac_W20')) if ho else None),
                     pass_fresh=(r['pass'] or {}).get('fresh', []), pass_reuse=(r['pass'] or {}).get('reuse', []),
                     ho_files=[f['file'] for f in ho['files']] if ho else [])
            json.dump(x, open(os.path.join(od, '%s_%s_%s.json' % (r['design'], r['noise'], r['p'])), 'w'), indent=0, default=float)
    print('wrote %s (%d points, %.0f s)' % (out, len(res), time.time() - t0))


if __name__ == '__main__':
    main()
