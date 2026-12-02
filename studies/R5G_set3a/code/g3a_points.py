"""R5G_set3a: set-3a growth operating points and paired tests from g3a.py outputs (held-out chunks).
    python3 g3a_points.py <out.json> --grow <grow dir> --pir <pass pir> [--suffix ''|_off2d] <stem> [<stem> ...]
stem = pass chunk path without extension (<dir>/<design>.<noise>.<p>.s<seed>): engine json, t60b npz, cand npz,
optional rs5/xw npz (P5X).  Growth files <grow>/<basename>.g3a<suffix>_p.npz (production set) and _r.npz (recovered).
Arms (score = -key, key in dB, higher is better; failures 1 - F > 1e-6 from the engine record):
  G:prod     production growth: production shots, key min(gX, gZ) (joint matching in Z)
  G:ZM       production shots, key min(gX, gZM), ZM = per-class min of joint matching and ZT weights
  G:J+CAND   G:prod plus CAND shots grown with joint matching only (the set-3b failure mode)
  G:ZM+CAND  G:ZM plus CAND-recovered shots: key min(gX, gZM, -10 log10(est_cat + 0.75 pwX))
  G:ZM+P5X   G:ZM plus the P5X-kept shots (est_cat5 < 0.02): key min(gXW, gZM, -10 log10(est_cat5 + 0.75 pwXW)),
             gXW = min(gX, gXB) when the no-window X split agrees, else min(gX, -gXB)  (R3P's XW in growth)
  +A3        attempts with a quiet catalyst preparation only, attempts = n_total P(quiet)
Volume: pass from R2J's vol3.py, growth 2285.9 (SI1000) or 2282.5 (SD6) qudit-rounds per shot that enters growth.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import r5lib as L  # noqa: E402

HOME = os.path.expanduser('~')
R2J = next(p for p in ('@QCAT_ROOT@/studies/R2J_steane/code', '@QCAT_ROOT@/studies/R2J_steane/code', HOME + '/mnt/qcat/studies/R2J_steane/code')
           if os.path.isdir(p))
INF = 1e300
LN10 = np.log(10.0)
GQR = {'SI1000': 2285.909090909091, 'SD6': 2282.5}
CAP5 = 0.02


def wdec(W):
    W = np.where(np.isfinite(W), W, INF)
    pred = (W[:, 1] < W[:, 0]).astype(np.uint8)
    lo, hi = W.min(axis=1), W.max(axis=1)
    gap = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
    return pred, gap


def zm(z, pre):
    WpZ, WtZ = z[pre + 'WpZ'], z[pre + 'WtZ']
    pZp, _ = wdec(WpZ)
    pZt, _ = wdec(WtZ)
    pZm, gZm = wdec(np.minimum(np.where(np.isfinite(WpZ), WpZ, INF), np.where(np.isfinite(WtZ), WtZ, INF)))
    FZm = np.where(pZm == pZp, z[pre + 'F'], np.where(pZm == pZt, z[pre + 'FZt'], np.nan))
    assert not np.isnan(FZm).any()
    return gZm, FZm, int((pZm != pZp).sum())


def gdb(x):
    return -10 * np.log10(np.maximum(x, 1e-300))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out'); ap.add_argument('stems', nargs='+')
    ap.add_argument('--grow', required=True); ap.add_argument('--pir', required=True); ap.add_argument('--suffix', default='')
    ap.add_argument('--prod-only', action='store_true', help='production shots only (placement comparisons)')
    ap.add_argument('--rec-min-db', type=float, default=-1e9, help='grow a recovered shot only when its pass-side key '
                    '-10 log10(est_cat + 0.75 pwX) is at least this (dB); no effect on cuts above it, less growth volume')
    a = ap.parse_args()
    stems = sorted(set(s[:-12] if s.endswith('.engine.json') else s for g in a.stems for s in (glob.glob(g + '.engine.json') or [g])))
    noise = os.path.basename(stems[0]).split('.')[1]
    C = {k: [] for k in ('ps', 'pb', 'pq', 'pid', 'gp_s', 'gp_b', 'gm_s', 'gm_b', 'rc_s', 'rc_b', 'rj_s', 'rj_b', 'rx_s', 'rx_b',
                         'rq', 'rxq', 'rid', 'rxid', 'xs', 'xb', 'cs', 'cb')}
    nt = nrows = nquiet = 0
    used, engs, info = [], [], dict(zm_changed_prod=0, zm_changed_rec=0, xw_differs=0, ovZ_p=0, ovZ_r=0, n_p=0, n_r=0)
    for ci, st in enumerate(stems):
        b = os.path.basename(st)
        fp = os.path.join(a.grow, b + '.g3a%s_p.npz' % a.suffix)
        fr = os.path.join(a.grow, b + '.g3a%s_r.npz' % a.suffix)
        if not os.path.exists(fp):
            print('skip (no growth file)', b); continue
        c = np.load(st + '.cand.npz')
        has_rec = 'idx_rec' in c.files and len(c['idx_rec']) and not a.prod_only
        if has_rec and not os.path.exists(fr):
            print('skip (no recovered growth file)', b); continue
        e = json.load(open(st + '.engine.json'))['agg']['shots']
        z = np.load(sorted(glob.glob(st + '.jsonl.q*.npz'))[0])
        gp = np.load(fp)
        assert np.array_equal(gp['p_idx'], c['idx_ok']), ('production set', b)
        pe = 0.75 * z['pwX'] + z['pwZ']; pq = c['quiet_ok'].astype(bool); pid = ci * 10 ** 7 + c['idx_ok'].astype(np.int64)
        C['ps'].append(pe); C['pb'].append(1 - z['F']); C['pq'].append(pq); C['pid'].append(pid)
        gZm, FZm, nch = zm(gp, 'p_')
        info['zm_changed_prod'] += nch; info['ovZ_p'] += int(gp['p_ovZ'].sum()); info['n_p'] += len(FZm)
        C['gp_s'].append(-np.minimum(gp['p_gX'], gp['p_gZ'])); C['gp_b'].append(1 - gp['p_F'])
        C['gm_s'].append(-np.minimum(gp['p_gX'], gZm)); C['gm_b'].append(1 - FZm)
        if has_rec:
            gr = np.load(fr)
            # the growth file may hold a subset of the recovered shots (g3a.py --rec-min-db): align by row index
            P_ = np.searchsorted(c['idx_rec'], gr['r_idx'])
            assert np.array_equal(c['idx_rec'][np.minimum(P_, len(c['idx_rec']) - 1)], gr['r_idx']), ('recovered set', b)
            cc = {k: c[k][P_] for k in ('est_cat', 'pwX', 'pwZ', 'F', 'quiet_rec', 'idx_rec')}
            rq = cc['quiet_rec'].astype(bool); rid = ci * 10 ** 7 + cc['idx_rec'].astype(np.int64)
            rgZm, rFZm, nch = zm(gr, 'r_')
            info['zm_changed_rec'] += nch; info['ovZ_r'] += int(gr['r_ovZ'].sum()); info['n_r'] += len(rFZm)
            gC = gdb(cc['est_cat'] + 0.75 * cc['pwX'])
            kc = gC >= a.rec_min_db        # pre-growth filter: a recovered shot below it is not grown (and not accepted)
            C['rc_s'].append(-np.minimum(np.minimum(gr['r_gX'], rgZm), gC)[kc]); C['rc_b'].append((1 - rFZm)[kc])
            C['rj_s'].append(-np.minimum(np.minimum(gr['r_gX'], gr['r_gZ']), gC)[kc]); C['rj_b'].append((1 - gr['r_F'])[kc])
            C['rq'].append(rq[kc]); C['rid'].append(rid[kc])
            C['cs'].append((0.75 * cc['pwX'] + cc['pwZ'] + cc['est_cat'])[kc]); C['cb'].append((1 - cc['F'])[kc])
            if os.path.exists(st + '.rs5.npz') and os.path.exists(st + '.xw.npz') and 'r_gXB' in gr.files:
                r5 = np.load(st + '.rs5.npz'); xw = np.load(st + '.xw.npz')
                e5 = (r5['est_cat5'] if 'est_cat5' in r5.files else r5['est_cat'])[P_]
                xw = {'pwXW': xw['pwXW'][P_]}
                k5 = e5 < CAP5
                same = gr['r_pXB'] == gr['r_pX']
                info['xw_differs'] += int((~same).sum())
                gXW = np.where(same, np.minimum(gr['r_gX'], gr['r_gXB']), np.minimum(gr['r_gX'], -gr['r_gXB']))
                gC5 = gdb(e5 + 0.75 * xw['pwXW'])
                k5 = k5 & (gC5 >= a.rec_min_db)
                sx = -np.minimum(np.minimum(gXW, rgZm), gC5)
                C['rx_s'].append(sx[k5]); C['rx_b'].append((1 - rFZm)[k5]); C['rxq'].append(rq[k5]); C['rxid'].append(rid[k5])
                C['xs'].append((0.75 * xw['pwXW'] + cc['pwZ'] + e5)[k5]); C['xb'].append((1 - cc['F'])[k5])
        nt += e; nrows += int(c['n_rows']); nquiet += int(c['n_quiet']); used.append(b); engs.append(st + '.engine.json')
    cat = lambda k, dt=float: np.concatenate(C[k]).astype(dt) if C[k] else np.zeros(0, dt)  # noqa: E731
    pq = cat('pq', bool); pid = cat('pid', np.int64); rq = cat('rq', bool); rid = cat('rid', np.int64)
    rxq = cat('rxq', bool); rxid = cat('rxid', np.int64)
    pqu = nquiet / nrows
    v = L.vol3(a.pir, engs, R2J)
    VG = GQR[noise]
    Vp = v['V_attempt'] * nt if v else None
    VpA3 = (pqu * v['V_attempt'] + (1 - pqu) * v['V_restart']) * nt if v else None
    npr, nrc, nrx = len(pid), len(rid), len(rxid)
    nprq, nrcq, nrxq = int(pq.sum()), int(rq.sum()), int(rxq.sum())
    def V_(base, n):
        return (base + VG * n) if base is not None else None
    ps, pb = cat('ps'), cat('pb')
    arms = {
        'P:PROD': L.Arm(ps, pb, pid, nt, Vp, 'P:PROD'),
        'P:CAND+A3': L.Arm(np.r_[ps[pq], cat('cs')[rq]], np.r_[pb[pq], cat('cb')[rq]], np.r_[pid[pq], rid[rq]], nt * pqu, VpA3, 'P:CAND+A3'),
        'G:prod': L.Arm(cat('gp_s'), cat('gp_b'), pid, nt, V_(Vp, npr), 'G:prod'),
        'G:prod+A3': L.Arm(cat('gp_s')[pq], cat('gp_b')[pq], pid[pq], nt * pqu, V_(VpA3, nprq), 'G:prod+A3'),
        'G:ZM': L.Arm(cat('gm_s'), cat('gm_b'), pid, nt, V_(Vp, npr), 'G:ZM'),
        'G:ZM+A3': L.Arm(cat('gm_s')[pq], cat('gm_b')[pq], pid[pq], nt * pqu, V_(VpA3, nprq), 'G:ZM+A3'),
    }
    if nrc:
        arms['G:J+CAND'] = L.Arm(np.r_[cat('gp_s'), cat('rj_s')], np.r_[cat('gp_b'), cat('rj_b')], np.r_[pid, rid], nt, V_(Vp, npr + nrc), 'G:J+CAND')
        arms['G:ZM+CAND'] = L.Arm(np.r_[cat('gm_s'), cat('rc_s')], np.r_[cat('gm_b'), cat('rc_b')], np.r_[pid, rid], nt, V_(Vp, npr + nrc), 'G:ZM+CAND')
        arms['G:ZM+CAND+A3'] = L.Arm(np.r_[cat('gm_s')[pq], cat('rc_s')[rq]], np.r_[cat('gm_b')[pq], cat('rc_b')[rq]],
                                     np.r_[pid[pq], rid[rq]], nt * pqu, V_(VpA3, nprq + nrcq), 'G:ZM+CAND+A3')
    if nrx:
        xs, xb = cat('xs'), cat('xb')
        arms['P:P5X+A3'] = L.Arm(np.r_[ps[pq], xs[rxq]], np.r_[pb[pq], xb[rxq]], np.r_[pid[pq], rxid[rxq]], nt * pqu, VpA3, 'P:P5X+A3')
        arms['G:ZM+P5X'] = L.Arm(np.r_[cat('gm_s'), cat('rx_s')], np.r_[cat('gm_b'), cat('rx_b')], np.r_[pid, rxid], nt, V_(Vp, npr + nrx), 'G:ZM+P5X')
        arms['G:ZM+P5X+A3'] = L.Arm(np.r_[cat('gm_s')[pq], cat('rx_s')[rxq]], np.r_[cat('gm_b')[pq], cat('rx_b')[rxq]],
                                    np.r_[pid[pq], rxid[rxq]], nt * pqu, V_(VpA3, nprq + nrxq), 'G:ZM+P5X+A3')
    tests = {}
    for a1, a0 in (('G:ZM', 'G:prod'), ('G:ZM+A3', 'G:prod+A3'), ('G:ZM+CAND', 'G:ZM'), ('G:ZM+CAND', 'G:J+CAND'),
                   ('G:ZM+CAND+A3', 'G:prod+A3'), ('G:ZM+P5X', 'G:ZM+CAND'), ('G:ZM+P5X+A3', 'G:ZM+CAND+A3'),
                   ('G:ZM+P5X+A3', 'G:prod+A3')):
        if a1 in arms and a0 in arms:
            tests['%s vs %s' % (a1, a0)] = L.paired(arms[a0], arms[a1])
    # growth-stage failures over all grown shots (any cut): production shots
    gpb, gmb = cat('gp_b'), cat('gm_b')
    info.update(growth_fail_prod_all=int((gpb > L.FAIL).sum()), growth_fail_ZM_all=int((gmb > L.FAIL).sum()),
                pass_fail_prod_all=int((pb > L.FAIL).sum()), n_prod=npr, n_rec=nrc, n_p5x=nrx)
    res = dict(chunks=used, n_chunks=len(used), nt=nt, p_quiet=pqu, noise=noise, suffix=a.suffix, vol=v, info=info,
               arms={k: x.summary() for k, x in arms.items()}, tests=tests)
    json.dump(res, open(a.out, 'w'), indent=1, default=float)
    print('%d chunks, %d attempts, P(quiet) %.4f, %s' % (len(used), nt, pqu, json.dumps(info)))
    for k, x in arms.items():
        print('  %-14s %s' % (k, L.fmt_arm(x.summary())))
    for k, t in tests.items():
        print('  %s: %s' % (k, L.fmt_tests(t)))


if __name__ == '__main__':
    main()
