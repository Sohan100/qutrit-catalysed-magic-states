"""R6A_decide: calibration of the adopted set-3 stack on the campaign's p = 1e-3 chunks (fresh campaign chunks plus the
reused held-out chunks, the same stems as R5F's harvest).  Per design and shot class: failures k (1 - F > 1e-6, exact
engine record) against the predicted sum of est per est decade, with the one-sided Poisson tail P(K >= k | sum est).
Operating points (dmc_lib.Point, 90% Poisson limits) of the adopted arm and of the same arm without recovered shots,
so a recovered class that costs yield below some P shows up as a higher Y@P of the production-only arm.
    python3 cal6.py <out.json> <design> [<design> ...]      (designs dev17l dev22q dev18j dev22j s3a s3as)
Runs in the laptop sandbox (QROOT ~/mnt/qcat) or on the Windows worker (@QCAT_ROOT@)."""
import glob
import json
import os
import re
import sys
import time

import numpy as np
from scipy.stats import poisson

ROOTS = ('@QCAT_ROOT@', os.path.expanduser('~/mnt/qcat'))
QROOT = os.environ.get('QROOT') or next((r for r in ROOTS if os.path.isdir(r + '/data')), '@QCAT_ROOT@')
DATA = QROOT + '/data'
R5 = DATA + '/R5C_campaign'
sys.path.insert(0, QROOT + '/root/tmp/claude-0/scratch/c25/dmc')
from dmc_lib import Point, FAIL_EPS  # noqa: E402

NOISE = {'dev17l': 'SI1000', 'dev22q': 'SD6', 'dev18j': 'SI1000', 'dev22j': 'SD6', 's3a': 'SI1000', 's3as': 'SD6', 's3a_prod': 'SI1000'}
BINS = ((0, 1e-8), (1e-8, 1e-7), (1e-7, 1e-6), (1e-6, 1e-5), (1e-5, 1e-4), (1e-4, 1e-3), (1e-3, 1e-2), (1e-2, 10.0))
PT = (1e-4, 3e-5, 1e-5, 3e-6, 1e-6, 3e-7, 1e-7)
YS = (0.35, 0.3, 0.25, 0.2, 0.175, 0.15, 0.125, 0.1)
CAP = 1e-2
CAP5 = 0.02


def q_npz(st):
    return np.load(sorted(glob.glob(st + '.jsonl.q*.npz'))[0])


def n_total(st):
    return int(json.load(open(st + '.engine.json'))['agg']['shots'])


def stems(design, p='0.001'):
    """R5F harvest stems: fresh campaign chunks (points file written) plus the reused held-out chunks"""
    noise = NOISE[design]
    if design == 's3a_prod':
        # production-circuit reference (R5F's 3a_prodcircuit): campaign s84001-03 plus R4V's s71101-08
        W = '%s/s3a_%s_%s' % (R5, noise, p)
        fr = [f[:-12] for f in sorted(glob.glob('%s/s3a.%s.%s.s*.engine.json' % (W, noise, p)))]
        fr = [s for s in fr if os.path.exists(s + '.cand.npz') and os.path.exists(s + '.rs5.npz') and os.path.exists(s + '.xw.npz')
              and glob.glob(s + '.jsonl.q*.npz')]
        ru = [f[:-12] for f in sorted(glob.glob(DATA + '/R4V_verify/s3a/s3a.SI1000.0.001.s711*.engine.json'))]
        ru = [s for s in ru if all(os.path.exists(s + x) for x in ('.cand.npz', '.rs5.npz', '.xw.npz')) and glob.glob(s + '.jsonl.q*.npz')]
        return fr, ru
    if design in ('s3a', 's3as'):
        pref = 's3arx' if design == 's3a' else 's3asrx'
        W = '%s/%s_%s_%s' % (R5, design, noise, p)
        fr = []
        for f in sorted(glob.glob('%s/points_%s_%s_%s_s*.json' % (W, design, noise, p))):
            st = '%s/%s.%s.%s.s%s' % (W, pref, noise, p, re.search(r'_s(\d+)\.json$', f).group(1))
            if os.path.exists(st + '.engine.json') and os.path.exists(st + '.cand.npz') and glob.glob(st + '.jsonl.q*.npz'):
                fr.append(st)
        if design == 's3a':
            ru = [f[:-12] for f in sorted(glob.glob(DATA + '/R5G_set3a/s3arx/s3arx.SI1000.0.001.s750*.engine.json'))]
            need = ('.cand.npz', '.rs5.npz', '.xw.npz')
        else:
            ru = [f[:-12] for f in sorted(glob.glob(DATA + '/R4V_verify/s3rx/s3asrx.SD6.0.001.s*.engine.json'))]
            ru += [f[:-12] for f in sorted(glob.glob(DATA + '/R2J_steane/heldout/s3asrx.SD6.0.001.s53201.engine.json'))]
            need = ('.cand.npz',)
        ru = [s for s in ru if all(os.path.exists(s + x) for x in need) and glob.glob(s + '.jsonl.q*.npz')]
        return fr, ru
    W = '%s/%s_%s_%s' % (R5, design, noise, p)
    fr = []
    for f in sorted(glob.glob('%s/points_%s_%s_%s_s*.json' % (W, design, noise, p))):
        st = '%s/%srx.%s.%s.s%s' % (W, design, noise, p, re.search(r'_s(\d+)\.json$', f).group(1))
        if os.path.exists(st + '.engine.json'):
            fr.append(st)
    Wr = '%s/reuse/%s_%s_0.001' % (R5, design, noise)
    ru = [f[:-12] for f in sorted(glob.glob('%s/%srx.%s.0.001.s*.engine.json' % (Wr, design, noise)))]
    if design in ('dev17l', 'dev22q'):
        need = ['.r2iC.npz', '.r2iV.json'] + (['.r2iD.npz'] if design == 'dev22q' else [])
    else:
        need = ['.cand.npz', '.r2iV.json', '.p5.npz'] + (['.dport.npz'] if design == 'dev22j' else [])
    ru = [s for s in ru if all(os.path.exists(s + x) for x in need)]
    return fr, ru


def load(design, sts):
    """per class: est (score, lower = better), bad = 1 - F, quiet flag (A3, set 3a only), chunk-local ids"""
    C = {}
    nt = 0
    nrows = nquiet = 0
    info = dict(D_sel=0, D_moved=0, D_moved_fail=0, D_moved_sum=0.0, D_moved_from_hi=0)

    def add(cls, e, b, q=None):
        d = C.setdefault(cls, dict(e=[], b=[], q=[]))
        d['e'].append(np.asarray(e, float))
        d['b'].append(np.clip(np.asarray(b, float), 0, None))
        d['q'].append(np.ones(len(e), bool) if q is None else np.asarray(q, bool))
    for st in sts:
        nt += n_total(st)
        z = q_npz(st)
        pe = 0.75 * z['pwX'] + z['pwZ']
        pb = 1 - z['F']
        if design in ('dev17l', 'dev22q'):
            add('prod', pe, pb)
            if design == 'dev22q':
                dz = np.load(st + '.r2iD.npz')
                eD, bD = pe.copy(), pb.copy()
                eD[dz['sel']] = dz['est_D']
                bD[dz['sel']] = 1 - dz['F_D']
                add('prod+D', eD, bD)
                mv = dz['est_D'] < 1e-7
                info['D_sel'] += len(dz['sel']); info['D_moved'] += int(mv.sum())
                info['D_moved_fail'] += int(((1 - dz['F_D'])[mv] > FAIL_EPS).sum())
                info['D_moved_sum'] += float(dz['est_D'][mv].sum())
                info['D_moved_from_hi'] += int((mv & (pe[dz['sel']] >= 1e-4)).sum())
            cz = np.load(st + '.r2iC.npz')
            if len(cz['idx_rec']):
                add('rec:C', 0.75 * cz['pwX'] + cz['pwZ'] + cz['est_cat'], 1 - cz['F'])
        elif design in ('dev18j', 'dev22j'):
            add('prod', pe, pb)
            if design == 'dev22j':
                dz = np.load(st + '.dport.npz')
                eD, bD = pe.copy(), pb.copy()
                eD[dz['sel']] = dz['estD']
                bD[dz['sel']] = 1 - dz['FD']
                add('prod+D', eD, bD)
                mv = dz['estD'] < 1e-7
                info['D_sel'] += len(dz['sel']); info['D_moved'] += int(mv.sum())
                info['D_moved_fail'] += int(((1 - dz['FD'])[mv] > FAIL_EPS).sum())
                info['D_moved_sum'] += float(dz['estD'][mv].sum())
            c = np.load(st + '.cand.npz')
            if 'idx_rec' in c.files and len(c['idx_rec']):
                er = 0.75 * c['pwX'] + c['pwZ'] + c['est_cat']
                kk = er < CAP
                add("rec:C'", er[kk], (1 - c['F'])[kk])
            p = np.load(st + '.p5.npz')
            em = 0.75 * p['pwX4'] + np.maximum(p['pwZ3'], p['pwZ4']) + p['est_cat4']
            mm = p['in4'].astype(bool) & (em < CAP)
            add('rec:P4m', em[mm], (1 - p['F4'])[mm])
        else:
            c = np.load(st + '.cand.npz')
            pq = c['quiet_ok'].astype(bool)
            nrows += int(c['n_rows']); nquiet += int(c['n_quiet'])
            add('prod', pe, pb, pq)
            if 'idx_rec' in c.files and len(c['idx_rec']):
                rq = c['quiet_rec'].astype(bool)
                add('rec:CAND', 0.75 * c['pwX'] + c['pwZ'] + c['est_cat'], 1 - c['F'], rq)
                if os.path.exists(st + '.rs5.npz') and os.path.exists(st + '.xw.npz'):
                    r5 = np.load(st + '.rs5.npz')
                    x = np.load(st + '.xw.npz')
                    e5 = r5['est_cat5'] if 'est_cat5' in r5.files else r5['est_cat']
                    k5 = e5 < CAP5
                    add('rec:P5X', (0.75 * x['pwXW'] + c['pwZ'] + e5)[k5], (1 - c['F'])[k5], rq[k5])
    out = {}
    for cls, d in C.items():
        out[cls] = {k: np.concatenate(v) for k, v in d.items()}
    pq = (nquiet / nrows) if nrows else 1.0
    return out, nt, pq, info


def bins(e, b):
    rows = []
    for lo, hi in BINS:
        m = (e > lo) & (e <= hi)
        k = int((b[m] > FAIL_EPS).sum())
        s = float(e[m].sum())
        rows.append(dict(lo=lo, hi=hi, n=int(m.sum()), k=k, sum_est=s, sum_bad=float(b[m].sum()),
                         p_hi=float(poisson.sf(k - 1, s)) if k else 1.0))
    return rows


def y_at_p(pt, t):
    n = len(pt.est)
    if not n:
        return None
    P = pt.cs[1:] / np.arange(1, n + 1)
    ok = np.flatnonzero(P <= t)
    return None if not len(ok) else pt.at_n(ok[-1] + 1)


def arm_summary(e, b, isrec, nt):
    pt = Point(e, b, nt)
    o = np.argsort(np.where(np.isfinite(e), e, np.inf), kind='stable')
    rec_sorted = isrec[o]
    bad_sorted = np.clip(b[o], 0, None) > FAIL_EPS
    res = dict(n_acc=int(len(e)), Ymax=len(e) / nt, y_at_p={}, at_y={})
    for t in PT:
        r = y_at_p(pt, t)
        if r is not None:
            n = r['n_acc']
            r = dict(r, n_rec=int(rec_sorted[:n].sum()), k_rec=int((rec_sorted[:n] & bad_sorted[:n]).sum()))
        res['y_at_p']['%g' % t] = r
    for Y in YS:
        r = pt.at_yield(Y)
        if r is not None:
            n = r['n_acc']
            r = dict(r, n_rec=int(rec_sorted[:n].sum()), k_rec=int((rec_sorted[:n] & bad_sorted[:n]).sum()))
        res['at_y']['%g' % Y] = r
    return res


ADOPT = {'dev17l': ('prod', 'rec:C'), 'dev22q': ('prod+D', 'rec:C'), 'dev18j': ('prod', 'rec:P4m'),
         'dev22j': ('prod+D', 'rec:P4m'), 's3a': ('prod', 'rec:P5X'), 's3as': ('prod', 'rec:CAND'), 's3a_prod': ('prod', 'rec:P5X')}


def design_report(design):
    fr, ru = stems(design)
    sts = fr + ru
    C, nt, pq, info = load(design, sts)
    A3 = design in ('s3a', 's3as', 's3a_prod')
    rep = dict(design=design, n_chunks=len(sts), fresh=len(fr), reuse=len(ru), n_total=nt, p_quiet=pq, info=info,
               classes={}, arms={})
    for cls, d in C.items():
        rep['classes'][cls] = dict(all=bins(d['e'], d['b']))
        if A3:
            rep['classes'][cls]['quiet'] = bins(d['e'][d['q']], d['b'][d['q']])
    pc, rc = ADOPT[design]
    P, R = C[pc], C.get(rc)
    ntA = nt * pq if A3 else nt
    selP = P['q'] if A3 else np.ones(len(P['e']), bool)
    e0, b0 = P['e'][selP], P['b'][selP]
    rep['arms']['production only'] = arm_summary(e0, b0, np.zeros(len(e0), bool), ntA)
    if R is not None:
        selR = R['q'] if A3 else np.ones(len(R['e']), bool)
        e1 = np.r_[e0, R['e'][selR]]
        b1 = np.r_[b0, R['b'][selR]]
        isr = np.r_[np.zeros(len(e0), bool), np.ones(int(selR.sum()), bool)]
        rep['arms']['adopted (%s + %s)' % (pc, rc)] = arm_summary(e1, b1, isr, ntA)
    if R is not None and os.environ.get('CAL6_SCALE'):
        # ranking check only: the recovered class enters with est x m (m from earlier rounds' calibration), same shots
        for m in [float(v) for v in os.environ['CAL6_SCALE'].split(',')]:
            selR = R['q'] if A3 else np.ones(len(R['e']), bool)
            e1 = np.r_[e0, m * R['e'][selR]]
            b1 = np.r_[b0, R['b'][selR]]
            isr = np.r_[np.zeros(len(e0), bool), np.ones(int(selR.sum()), bool)]
            rep['arms']['adopted, recovered est x%g' % m] = arm_summary(e1, b1, isr, ntA)
    if design in ('s3a', 's3a_prod') and 'rec:CAND' in C:
        R2 = C['rec:CAND']
        e1 = np.r_[e0, R2['e'][R2['q']]]
        b1 = np.r_[b0, R2['b'][R2['q']]]
        isr = np.r_[np.zeros(len(e0), bool), np.ones(int(R2['q'].sum()), bool)]
        rep['arms']['CAND+A3 (reference)'] = arm_summary(e1, b1, isr, ntA)
    if design in ('dev18j', 'dev22j') and "rec:C'" in C:
        R2 = C["rec:C'"]
        e1 = np.r_[e0, R2['e']]
        b1 = np.r_[b0, R2['b']]
        isr = np.r_[np.zeros(len(e0), bool), np.ones(len(R2['e']), bool)]
        rep['arms']["C' (reference)"] = arm_summary(e1, b1, isr, ntA)
    return rep


def fmt_bins(rows):
    return ' | '.join('(%.0e,%.0e] %d/%.2g n%d%s' % (r['lo'], r['hi'], r['k'], r['sum_est'], r['n'],
                                                     (' p%.2g' % r['p_hi']) if r['k'] and r['p_hi'] < 0.05 else '')
                      for r in rows if r['n'])


def main():
    out = sys.argv[1]
    res = {}
    if os.path.exists(out):
        try:
            res = json.load(open(out))
        except Exception:
            res = {}
    for design in sys.argv[2:]:
        t0 = time.time()
        rep = design_report(design)
        res[design] = rep
        print('== %s: %d chunks (fresh %d, reuse %d), %d attempts, P(quiet) %.3f, %.0fs' % (
            design, rep['n_chunks'], rep['fresh'], rep['reuse'], rep['n_total'], rep['p_quiet'], time.time() - t0))
        if rep['info'].get('D_sel'):
            print('   D: %s' % json.dumps(rep['info']))
        for cls, d in rep['classes'].items():
            for part, rows in d.items():
                print('   %-8s %-5s %s' % (cls, part, fmt_bins(rows)))
        for arm, s in rep['arms'].items():
            cells = []
            for t, r in s['y_at_p'].items():
                cells.append('Y@%s %s' % (t, '-' if r is None else '%.4f (k%d, rec %d/%d, cut %.1e)' % (
                    r['A'], r['k'], r['k_rec'], r['n_rec'], r['cut'])))
            print('   %-28s Ymax %.4f | %s' % (arm, s['Ymax'], ' | '.join(cells)))
        json.dump(res, open(out, 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
