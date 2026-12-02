"""R5F_fix copy of R5C's harvest.py: set 3a on R5G's stack (r5f3a.py: s3arx with P5X, Gf growth and the D arm, s3as rx
with Gf growth, the production-circuit s3a chunks apart as design s3a_prod, set key 3a_prodcircuit). Output in
@QCAT_ROOT@/data/R5F_fix/results. Everything else as R5C's version:
R5C harvest (laptop: worker job or sandbox): pool every finished chunk per (design, noise, p) into
@QCAT_ROOT@/data/R5C_campaign/results/<key>.json.
    python harvest.py [all | set3 | set2 | cult] [--p 0.001,0.0005,...] [--only <design>,...]
Set 3: R4V's points.py family loaders (compact, deep, s3a) on fresh chunks plus reused held-out chunks of the adopted
circuit; the no-growth pool takes every chunk with the pass stages, the growth pool every chunk with the growth stage.
Set 2: s2k pass arms with points.py (R2K loaders), s2qj pass arms with R4S's s_pool.py, the Z2G hand-off with R4H's
summ_r4h rules (W = 20 adopted, W = 30 kept) on fresh and reused hand-off npz, with A3 for s2qj.
Cultivation: per (noise, d1, p) a table over the distinct gap values (accepted count, sum of 1 - F, failures), so the
cloud merge can add the cloud chunks.  Every P(Y) point uses dmc_lib.Point (failures 1 - F > 1e-6, 90% Poisson limits
scaled by the mean infidelity of the failures), Y@P is the largest yield whose running mean P is at most P."""
import glob, json, os, re, subprocess, sys, time
import numpy as np
ROOTS = ('@QCAT_ROOT@', os.path.expanduser('~/mnt/qcat'))
QROOT = next((r for r in ROOTS if os.path.isdir(r + '/data')), '@QCAT_ROOT@')
DATA = QROOT + '/data'
R5 = DATA + '/R5C_campaign'
OUT = DATA + '/R5F_fix/results'
sys.path.insert(0, QROOT + '/root/tmp/claude-0/scratch/c25/dmc')
sys.path.insert(0, DATA + '/R4V_verify/stack')
from dmc_lib import Point  # noqa: E402
import points as PT  # noqa: E402

YGRID = (0.005, 0.01, 0.02, 0.03, 0.05, 0.075, 0.1, 0.125, 0.15, 0.175, 0.2, 0.25, 0.3, 0.35, 0.4, 0.45, 0.5, 0.6, 0.7, 0.8, 0.9)
PGRID = (1e-3, 3e-4, 1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7)
NOISE = {'dev17l': 'SI1000', 'dev22q': 'SD6', 'dev18j': 'SI1000', 'dev22j': 'SD6', 's3a': 'SI1000', 's3as': 'SD6', 's3a_prod': 'SI1000'}
FAM = {'dev17l': 'compact', 'dev22q': 'compact', 'dev18j': 'deep', 'dev22j': 'deep', 's3a': 's3a', 's3as': 's3a', 's3a_prod': 's3a'}
DX = {'dev17l': 'dev17lrx', 'dev22q': 'dev22qrx', 'dev18j': 'dev18jrx', 'dev22j': 'dev22jrx', 's3a': 's3arx', 's3as': 's3asrx', 's3a_prod': 's3a'}
SET = {'dev17l': '3b_compact', 'dev22q': '3b_compact', 'dev18j': '3b_deep', 'dev22j': '3b_deep', 's3a': '3a', 's3as': '3a',
       's2k': '2b', 's2qj': '2a', 's3a_prod': '3a_prodcircuit'}
ADOPT = {'dev17l': ('pass:C', 'grow:ZM+C'), 'dev22q': ('pass:CD', 'grow:ZM+C'), 'dev18j': ('pass:P4m', "grow:ZM+C'"),
         'dev22j': ('pass:P4m+D', "grow:ZM+C'"), 's3a': ('P5X+A3', 'G:ZM+P5X+A3'), 's3as': ('CAND+A3', 'G:ZM+CAND+A3'),
         's3a_prod': ('P5X+A3', 'G:ZM+P5X+A3'),
         's2k': ('pass:catEW30', 'ho:Z2G_W20'), 's2qj': ('PROD_W30_A3', 'ho:Z2G_W20_A3')}
PS = ('0.001', '0.0005', '0.002', '0.0003', '0.0001')


def summary(est, bad, nt, V=None, unit='qudit-rounds'):
    """P(Y) points of one arm from per-shot scores (lower = better, inf = rejected) and 1 - F, nt attempts"""
    est = np.asarray(est, float); bad = np.asarray(bad, float)
    pt = Point(est, bad, nt if nt >= 1 else 1)
    pt.n_total = float(nt)          # A3 attempts can be fractional
    n_acc = len(pt.est)
    al = pt.all()
    r = dict(n_total=float(nt), n_acc=int(n_acc), Ymax=(n_acc / nt) if nt else 0.0, k_all=int(al['k']) if al else 0,
             V_total=V, unit=unit, points=[], y_at_p=[], frontier=[])

    def row(q, **kw):
        if q is None:
            return None
        d = dict(Y=q['n_acc'] / nt, n=int(q['n_acc']), k=int(q['k']), P=float(q['P']), P_lo=float(q['P_lo']),
                 P_hi=float(q['P_hi']), cut=float(q['cut']), V_per_out=(V / q['n_acc']) if V else None)
        d.update(kw)
        return d
    for Y in YGRID:
        n = int(np.ceil(Y * nt - 1e-9))
        if 0 < n <= n_acc:
            r['points'].append(row(pt.at_n(n), at=Y))
    if n_acc:
        r['points'].append(row(al, at='Ymax'))
        Pm = pt.cs[1:] / np.arange(1, n_acc + 1)
        for t in PGRID:
            ok = np.flatnonzero(Pm <= t)
            if len(ok):
                r['y_at_p'].append(row(pt.at_n(int(ok[-1]) + 1), target=t))
        r['frontier'] = [row(q) for q in pt.frontier(40)]
    return r


class Capture:
    """stand-in for points.curve: keeps each arm's arrays and returns the dmc_lib summary"""
    def __init__(self):
        self.arms = []

    def __call__(self, est, bad, nt, V=None):
        s = summary(est, bad, nt, V)
        self.arms.append(s)
        return s


def run_family(fam, stems):
    cap = Capture()
    PT.curve = cap
    try:
        return PT.FAM[fam](stems)
    except Exception as e:            # keep the harvest going; the error lands in the result file
        import traceback
        return dict(n_chunks=len(stems), n_total=0, arms={}, error=traceback.format_exc()[-2000:])


def done_fresh(design, noise, p):
    W = '%s/%s_%s_%s' % (R5, design, noise, p)
    out = []
    for f in sorted(glob.glob('%s/points_%s_%s_%s_s*.json' % (W, design, noise, p))):
        seed = re.search(r'_s(\d+)\.json$', f).group(1)
        st = '%s/%s.%s.%s.s%s' % (W, DX[design], noise, p, seed)
        if os.path.exists(st + '.engine.json'):
            out.append(st)
    return out


def reuse_stems(design, noise, p, stage):
    """reused held-out chunks of the adopted circuit (1e-3 only) that carry the files of <stage> (pass or growth)"""
    if p != '0.001':
        return []
    if design in ('dev17l', 'dev22q', 'dev18j', 'dev22j'):
        W = '%s/reuse/%s_%s_0.001' % (R5, design, noise)
        st = [f[:-12] for f in sorted(glob.glob('%s/%srx.%s.0.001.s*.engine.json' % (W, design, noise)))]
        if FAM[design] == 'compact':
            need = ['.r2iC.npz', '.r2iV.json'] + (['.r2iD.npz'] if design == 'dev22q' else []) + (['.r2iG.npz'] if stage == 'growth' else [])
        else:
            need = ['.cand.npz', '.r2iV.json', '.p5.npz'] + (['.dport.npz'] if design == 'dev22j' else []) + (['.g3m.npz'] if stage == 'growth' else [])
        return [s for s in st if all(os.path.exists(s + x) for x in need)]
    if design == 's3a':
        st = [f[:-12] for f in sorted(glob.glob(DATA + '/R4V_verify/s3a/s3a.SI1000.0.001.s711*.engine.json'))]
        return [s for s in st if all(os.path.exists(s + x) for x in ('.cand.npz', '.rs5.npz', '.xw.npz'))]
    if design == 's3as':
        st = [f[:-12] for f in sorted(glob.glob(DATA + '/R4V_verify/s3rx/s3asrx.SD6.0.001.s*.engine.json'))]
        st += [f[:-12] for f in sorted(glob.glob(DATA + '/R2J_steane/heldout/s3asrx.SD6.0.001.s53201.engine.json'))]
        return [s for s in st if os.path.exists(s + '.cand.npz') and glob.glob(s + '.jsonl.q*.npz')]
    return []


def set3(design, p):
    if FAM[design] == 's3a':          # R5F: set 3a on R5G's stack
        return R3A.set3a(design, p)
    noise = NOISE[design]; fam = FAM[design]
    fresh = done_fresh(design, noise, p)
    rp, rg = reuse_stems(design, noise, p, 'pass'), reuse_stems(design, noise, p, 'growth')
    out = dict(design=design, set=SET[design], noise=noise, p=p, family=fam, adopted=ADOPT[design],
               fresh=[os.path.basename(s) for s in fresh], reuse_pass=[os.path.basename(s) for s in rp],
               reuse_growth=[os.path.basename(s) for s in rg], nogrowth=None, growth=None, time=time.strftime('%Y-%m-%d %H:%M:%S'))
    if fresh or rp:
        r = run_family(fam, fresh + rp)
        out['nogrowth'] = dict(n_chunks=r['n_chunks'], n_total=r['n_total'], error=r.get('error'),
                               arms={k: v for k, v in r['arms'].items() if not k.startswith('grow')})
    if fam != 's3a' and (fresh or rg):
        sg = [s for s in fresh if os.path.exists(s + ('.r2iG.npz' if fam == 'compact' else '.g3m.npz'))] + rg
        if sg:
            r = run_family(fam, sg)
            out['growth'] = dict(n_chunks=r['n_chunks'], n_total=r['n_total'], error=r.get('error'),
                                 arms={k: v for k, v in r['arms'].items() if k.startswith('grow')})
    return out


sys.path.insert(0, DATA + '/R5F_fix/code')
import r5f3a as R3A  # noqa: E402
R3A.bind(sys.modules[__name__])


# ------------------------------------------------------------------------------------------------------- set 2
sys.path.insert(0, R5 + '/code/z2g')
import summ_r4h as SR  # noqa: E402
SAFE = {'s2k': {'SI1000': R5 + '/code/z2g/full_safe_pairs_SI1000.json', 'SD6': R5 + '/code/z2g/full_safe_pairs_SD6.json'},
        's2qj': {'SI1000': R5 + '/code/z2g/full_safe_pairs_s2qj_SI1000.json', 'SD6': R5 + '/code/z2g/full_safe_pairs_SD6.json'}}


def pass_stem_of(z2g_file, design, noise, p):
    """source pass chunk of a hand-off npz: <pass stem>.h<seed>.npz. R5F: prefer the copy that carries the pass volume
    file (s2qj vol2.npz, s2k kvol.json). The z2g reuse jobs copy only engine, bb6 and jsonl into <point>/reuse."""
    nm = re.sub(r'\.h\d+\.npz$', '', os.path.basename(z2g_file))
    vext = '.vol2.npz' if design == 's2qj' else '.kvol.json'
    first = None
    for d in ('%s/%s_%s_%s/ch' % (R5, design, noise, p), '%s/%s_%s_%s/reuse' % (R5, design, noise, p),
              DATA + '/R2K_set2b/ch', DATA + '/B_handoff2/heldout', DATA + '/R4S_set2a/ho'):
        if os.path.exists('%s/%s.engine.json' % (d, nm)):
            if os.path.exists('%s/%s%s' % (d, nm, vext)):
                return '%s/%s' % (d, nm)
            first = first or '%s/%s' % (d, nm)
    return first


def ho_files(design, noise, p):
    fs = sorted(glob.glob('%s/%s_%s_%s/z2g/%s.%s.%s.s*.h*.npz' % (R5, design, noise, p, design, noise, p)))
    if design == 's2k':     # R4H's held-out hand-offs on R2K's and B's laptop chunks (never the cloud production chunks)
        fs += sorted(glob.glob('%s/R4H_handoff/out/s2k.%s.%s.s5*.h*.npz' % (DATA, noise, p)))
        fs += sorted(glob.glob('%s/R4H_handoff/out/s2k.%s.%s.s4*.h*.npz' % (DATA, noise, p)))
    seen, out = set(), []
    for f in fs:            # one hand-off per pass chunk (the first found)
        k = re.sub(r'\.h\d+\.npz$', '', os.path.basename(f))
        if k not in seen and not f.endswith('.tmp.npz'):
            seen.add(k); out.append(f)
    return out


def z2g_arms(design, noise, p, files):
    o, nt, vh, fs = SR.load(files)
    pirs = QROOT + '/root/home/claude/work/protosim/runs/pir'
    HX = np.array(json.load(open('%s/%s_%s_%s.outer.json' % (pirs, design, noise, p)))['HX'], dtype=np.uint8)
    safe = SR.safe_set(SAFE[design][noise], fs)
    # pass volume per attempt of each source chunk (qubit-rounds): s2k kvol EV_rounds_prod, s2qj vol2 EV_prod / EV_A3_prod
    chunk = o['chunk']; Vp = 0.0; VpA3 = 0.0; NA3 = 0.0; okV = True
    quiet = np.ones(len(chunk), bool)
    ev_known, n_unknown = [], 0
    for ci, f in enumerate(files):
        z = np.load(f); n = int(z['n_total'])
        st = pass_stem_of(f, design, noise, p)
        if design == 's2k':
            kv = (st + '.kvol.json') if st else None
            if kv and os.path.exists(kv):
                ev = json.load(open(kv))['EV_rounds_prod']; Vp += n * ev; ev_known.append(ev)
            else:
                n_unknown += n         # B's held-out chunks carry no kvol.json: mean EV of the other chunks of this point
        else:
            v2 = (st + '.vol2.npz') if st else None
            if v2 and os.path.exists(v2):
                V = np.load(v2)
                pq = float(V['p_quiet'])
                Vp += n * float(V['EV_prod']); VpA3 += n * pq * float(V['EV_A3_prod']); NA3 += n * pq
                quiet[chunk == ci] = V['quiet'][z['idx']]
            else:
                okV = False
    if design == 's2k' and n_unknown:
        if ev_known:
            Vp += n_unknown * float(np.mean(ev_known))
        else:
            okV = False
    out = {}
    for W in (20.0, 30.0):
        R, frac = SR.rules(o, HX, W, safe)
        for name in ('jointX', 'Z1P', 'Z2G'):
            est, bad = R[name]
            vh_all = vh
            out['ho:%s_W%d' % (name, W)] = summary(est, bad, nt, (Vp + vh_all) if okV else None, 'qubit-rounds')
            if design == 's2qj' and okV:
                # A3: only attempts with a quiet catalyst preparation count; the hand-off volume of the others is not spent
                frac_q = quiet.mean() if len(quiet) else 1.0
                out['ho:%s_W%d_A3' % (name, W)] = summary(np.where(quiet, est, np.inf), bad, NA3, VpA3 + vh * frac_q, 'qubit-rounds')
        if W == 20.0:
            out['_frac_W20'] = frac
    return out, nt


def set2_pass(design, noise, p):
    if design == 's2k':
        fr = [f[:-12] for f in sorted(glob.glob('%s/s2k_%s_%s/ch/s2k.%s.%s.s*.engine.json' % (R5, noise, p, noise, p)))]
        fr = [s for s in fr if os.path.exists(s + '.kcat.npz') and os.path.exists(s + '.kvol.json') and os.path.exists(s + '.jsonl.bb6.npz')]
        ru = [f[:-12] for f in sorted(glob.glob('%s/R2K_set2b/ch/s2k.%s.%s.s5*.engine.json' % (DATA, noise, p)))]
        ru = [s for s in ru if os.path.exists(s + '.kcat.npz') and os.path.exists(s + '.kvol.json')]
        if not fr and not ru:
            return None, [], []
        r = run_family('s2k', fr + ru)
        return dict(n_chunks=r['n_chunks'], n_total=r['n_total'], error=r.get('error'),
                    arms={k: v for k, v in r['arms'].items() if k.startswith('pass')}), fr, ru
    fr = [f[:-11] for f in sorted(glob.glob('%s/s2qj_%s_%s/ch/s2qj.%s.%s.s*.eval2.json' % (R5, noise, p, noise, p)))]
    ru = [f[:-11] for f in sorted(glob.glob('%s/R4S_set2a/ho/s2qj.%s.%s.s*.eval2.json' % (DATA, noise, p)))]
    st = fr + ru
    if not st:
        return None, [], []
    pref = '%s/pool_s2qj_%s_%s' % (OUT, noise, p)
    subprocess.run([sys.executable, DATA + '/R4S_set2a/code/s_pool.py', pref] + st, capture_output=True, text=True, timeout=3000)
    if not os.path.exists(pref + '.json'):
        return None, fr, ru
    d = json.load(open(pref + '.json'))
    arms = s2qj_arms(st)
    for nm in ('CANDE2_W30_A3',):
        a = d['arms'].get(nm)
        if a:
            arms[nm + ' (s_pool)'] = dict(n_total=a['n_attempts'], Ymax=a['Ymax'], k_all=a['k_all'], EV_per_attempt=a['EV'], unit='qubit-rounds',
                            frontier=[dict(Y=q['A'], P=q['P'], P_hi=q['P_hi'], k=q['k'], n=q['n'], cut=q['cut'],
                                           V_per_out=a['EV'] / q['A'] if q['A'] else None) for q in a['frontier']],
                            points=[dict(at=float(k[1:]), Y=q['A'], n=q['n_acc'], k=q['k'], P=q['P'], P_lo=q['P_lo'], P_hi=q['P_hi'],
                                         V_per_out=q.get('V_out')) for k, q in a.items() if k.startswith('Y0') and q],
                            y_at_p=[dict(target=float(k[4:]), Y=q['A'], n=q['n_acc'], k=q['k'], P=q['P'], P_hi=q['P_hi'],
                                         V_per_out=q.get('V_out')) for k, q in a.items() if k.startswith('YatP') and q])
    return dict(n_chunks=len(st), n_total=d['n_total'], p_quiet=d['p_quiet'], arms=arms, s_pool=pref + '.json',
                note='production arms rebuilt per shot as s_pool.py (A3: attempts N P(quiet)), CANDE2_W30_A3 from s_pool'), fr, ru


def s2qj_arms(stems):
    """R4S's production arms rebuilt per shot (as s_pool.py): est = 0.75 min(pwX, .5) + min(pwZ, .5), light-shot rule
    max(min wX, min wZ) <= W, A3 = only attempts with quiet catalyst preparation (attempts N P(quiet), restart volume)"""
    E0, W, B, Q = [], [], [], []
    N = Nq = 0.0; V = dict(prod=0.0, A3=0.0)
    for st in stems:
        z = np.load(st + '.bb6.npz'); v = np.load(st + '.vol2.npz')
        n = int(v['n_total']); pq = float(v['p_quiet'])
        E0.append(0.75 * np.minimum(z['pwX'], 0.5) + np.minimum(z['pwZ'], 0.5))
        W.append(np.maximum(z['wX'].min(axis=1), z['wZ'].min(axis=1))); B.append(1 - z['F']); Q.append(v['quiet'][z['idx']].astype(bool))
        N += n; Nq += n * pq; V['prod'] += n * float(v['EV_prod']); V['A3'] += n * pq * float(v['EV_A3_prod'])
    e0, w, b, q = np.concatenate(E0), np.concatenate(W), np.concatenate(B), np.concatenate(Q)
    out = {}
    for nm, lim, a3 in (('PROD', 20, False), ('PROD_W30', 30, False), ('PROD_A3', 20, True), ('PROD_W30_A3', 30, True)):
        est = np.where(w <= lim, e0, np.inf)
        if a3:
            out[nm] = summary(np.where(q, est, np.inf), b, Nq, V['A3'], 'qubit-rounds')
        else:
            out[nm] = summary(est, b, N, V['prod'], 'qubit-rounds')
    return out


def set2(design, noise, p):
    out = dict(design=design, set=SET[design], noise=noise, p=p, adopted=ADOPT[design], time=time.strftime('%Y-%m-%d %H:%M:%S'))
    ng, fr, ru = set2_pass(design, noise, p)
    out.update(nogrowth=ng, pass_fresh=[os.path.basename(s) for s in fr], pass_reuse=[os.path.basename(s) for s in ru])
    hf = ho_files(design, noise, p)
    out['ho_files'] = [os.path.basename(f) for f in hf]
    if hf:
        try:
            arms, nt = z2g_arms(design, noise, p, hf)
        except Exception:
            import traceback
            out['growth'] = dict(error=traceback.format_exc()[-2000:])
            return out
        frac = arms.pop('_frac_W20', None)
        out['growth'] = dict(n_chunks=len(hf), n_total=nt, arms=arms, frac_W20=frac,
                             note='hand-off into the 15x15 code; Z2G with W = 20 is adopted; s2qj A3 arms count quiet-preparation attempts')
    else:
        out['growth'] = None
    return out


# -------------------------------------------------------------------------------------------------- cultivation
def cult_point(noise, d1, p):
    """after-escape cultivation (GSJ end-to-end circuits, exact T): laptop chunks (cult/out) and the cloud chunks
    copied to cult/cloud (c25/cult_exact and c25/cult_quick, checkpoint files included: their attempts are complete);
    score = -gap (higher gap first), exact F, failures 1 - F > 1e-6"""
    pat = '%s_d%d_p%s_s*.npz' % (noise, d1, repr(float(p)))
    fs = sorted(glob.glob('%s/cult/out/%s' % (R5, pat))) + sorted(glob.glob('%s/cult/cloud/%s' % (R5, pat)))
    fs = [f for f in fs if not f.endswith('.tmp.npz')]
    # a laptop chunk that finished has no partial file left; skip laptop partials of chunks still running
    fs = [f for f in fs if not (f.endswith('.partial.npz') and '/cult/out/' in f.replace('\\', '/'))]
    if not fs:
        return None
    nt = 0; G = []; B = []
    for f in fs:
        z = np.load(f)
        nt += int(z['n_total']); G.append(z['gap'].astype(np.float64)); B.append(np.clip(1 - z['F'], 0, None))
    r = summary(-np.concatenate(G), np.concatenate(B), nt, None, 'qubit-rounds')
    r.update(noise=noise, d1=d1, p=p, files=[os.path.basename(f) for f in fs], score='-gap (dB)',
             note='after the escape into the d = 15 code; volume not recorded by the exact sampler')
    return r


def main():
    a = sys.argv[1:]
    what = a[0] if a and not a[0].startswith('--') else 'all'
    ps = a[a.index('--p') + 1].split(',') if '--p' in a else PS
    only = set(a[a.index('--only') + 1].split(',')) if '--only' in a else None
    os.makedirs(OUT, exist_ok=True)
    t0 = time.time()
    log = []
    if what in ('all', 'set3'):
        for d in ('dev17l', 'dev22q', 'dev18j', 'dev22j', 's3a', 's3as', 's3a_prod'):
            if only and d not in only:
                continue
            for p in ps:
                r = set3(d, p)
                if r['nogrowth'] or r['growth']:
                    json.dump(r, open('%s/%s_%s_%s.json' % (OUT, d, NOISE[d], p), 'w'), indent=0, default=float)
                    log.append('%s %s: fresh %d, reuse %d/%d' % (d, p, len(r['fresh']), len(r['reuse_pass']), len(r['reuse_growth'])))
    if what in ('all', 'set2'):
        for d in ('s2k', 's2qj'):
            if only and d not in only:
                continue
            for noise in ('SI1000', 'SD6'):
                for p in ps:
                    if p == '0.002':
                        continue
                    r = set2(d, noise, p)
                    if r['nogrowth'] or r['growth']:
                        json.dump(r, open('%s/%s_%s_%s.json' % (OUT, d, noise, p), 'w'), indent=0, default=float)
                        log.append('%s %s %s: pass %d+%d, ho %d' % (d, noise, p, len(r['pass_fresh']), len(r['pass_reuse']), len(r['ho_files'])))
    if what in ('all', 'cult'):
        for noise in ('SI1000', 'uniform'):
            for d1 in (3, 5):
                for p in ps:
                    t = cult_point(noise, d1, p)
                    if t:
                        json.dump(t, open('%s/cult_%s_d%d_%s.json' % (OUT, noise, d1, p), 'w'), indent=0, default=float)
                        log.append('cult %s d%d %s: %d files, %d attempts' % (noise, d1, p, len(t['files']), t['n_total']))
    log.append('harvest %s in %.0f s' % (what, time.time() - t0))
    open(OUT + '/harvest_log.txt', 'a').write(time.strftime('%Y-%m-%d %H:%M:%S ') + '; '.join(log) + '\n')
    print('\n'.join(log))


if __name__ == '__main__':
    main()
