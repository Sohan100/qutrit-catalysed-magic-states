"""R5G_set3a: D (XZ_hyb, r5g_d.py) on the set-3a pass, paired against the adopted pass on the same shots.
    python3 d_points.py <out.json> --ddir <dir of <basename>.r5gD.npz> <stem> [<stem> ...]
Arms (score = est, lower is better): PROD, CAND+A3, P5X+A3 (when <stem>.rs5.npz and .xw.npz exist), each without and
with D.  D replaces est and F of the production shots it re-decoded (production est >= thr) by est_D and F_D (exact).
Calibration: the shots D moves from est >= thr to est_D < 1e-7 (count, failures, summed est_D), re-scored shots per
est_D decade, and all decision changes with failures gained and lost.
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r5lib as L  # noqa: E402

CAP5 = 0.02
BINS = ((0, 1e-8), (1e-8, 1e-7), (1e-7, 1e-6), (1e-6, 1e-5), (1e-5, 1e-4), (1e-4, 1e-3), (1e-3, 1e-2), (1e-2, 1.0))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out'); ap.add_argument('stems', nargs='+'); ap.add_argument('--ddir', required=True)
    a = ap.parse_args()
    stems = sorted(set(s[:-12] if s.endswith('.engine.json') else s for g in a.stems for s in (glob.glob(g + '.engine.json') or [g])))
    K = {k: [] for k in ('pe', 'peD', 'pb', 'pbD', 'pq', 'pid', 'ce', 'cb', 'cq', 'cid', 'xe', 'xb', 'xq', 'xid')}
    cal = dict(sel=0, moved=0, moved_fail=0, moved_sum_est=0.0, flipX=0, flipZ=0, gained=0, lost=0, fail_prod_sel=0, fail_D_sel=0,
               n_unique=0, nmis=0)
    rs = []
    nt = nrows = nquiet = 0; used = []; p5 = True
    for ci, st in enumerate(stems):
        b = os.path.basename(st)
        fd = os.path.join(a.ddir, b + '.r5gD.npz')
        if not os.path.exists(fd):
            print('skip (no D file)', b); continue
        z = np.load(sorted(glob.glob(st + '.jsonl.q*.npz'))[0]); c = np.load(st + '.cand.npz'); d = np.load(fd)
        n = int(json.load(open(st + '.engine.json'))['agg']['shots'])
        assert len(z['F']) == int(c['n_ok'])
        pe = 0.75 * z['pwX'] + z['pwZ']; pb = 1 - z['F']
        assert np.allclose(pe[d['sel']], d['est_prod']) and np.allclose(z['F'][d['sel']], d['F_prod'])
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
        b0 = (1 - d['F_prod']) > L.FAIL; b1 = (1 - d['F_D']) > L.FAIL
        mv = (d['est_D'] < 1e-7)
        cal['sel'] += len(d['sel']); cal['moved'] += int(mv.sum()); cal['moved_fail'] += int((mv & b1).sum())
        cal['moved_sum_est'] += float(d['est_D'][mv].sum()); cal['flipX'] += int(d['flipX'].sum()); cal['flipZ'] += int(d['flipZ'].sum())
        cal['gained'] += int((b1 & ~b0).sum()); cal['lost'] += int((b0 & ~b1).sum())
        cal['fail_prod_sel'] += int(b0.sum()); cal['fail_D_sel'] += int(b1.sum()); cal['n_unique'] += int(d['n_unique']); cal['nmis'] += int(d['nmis'])
        rs.append((d['est_D'], b1))
        nt += n; nrows += int(c['n_rows']); nquiet += int(c['n_quiet']); used.append(b)
    cat = lambda k, dt=float: np.concatenate(K[k]).astype(dt) if K[k] else np.zeros(0, dt)  # noqa: E731
    pe, peD, pb, pbD, pq, pid = cat('pe'), cat('peD'), cat('pb'), cat('pbD'), cat('pq', bool), cat('pid', np.int64)
    ce, cb, cq, cid = cat('ce'), cat('cb'), cat('cq', bool), cat('cid', np.int64)
    pqu = nquiet / nrows
    arms = {'PROD': L.Arm(pe, pb, pid, nt), 'PROD+D': L.Arm(peD, pbD, pid, nt),
            'CAND+A3': L.Arm(np.r_[pe[pq], ce[cq]], np.r_[pb[pq], cb[cq]], np.r_[pid[pq], cid[cq]], nt * pqu),
            'CAND+A3+D': L.Arm(np.r_[peD[pq], ce[cq]], np.r_[pbD[pq], cb[cq]], np.r_[pid[pq], cid[cq]], nt * pqu)}
    if p5 and K['xe']:
        xe, xb, xq, xid = cat('xe'), cat('xb'), cat('xq', bool), cat('xid', np.int64)
        arms['P5X+A3'] = L.Arm(np.r_[pe[pq], xe[xq]], np.r_[pb[pq], xb[xq]], np.r_[pid[pq], xid[xq]], nt * pqu)
        arms['P5X+A3+D'] = L.Arm(np.r_[peD[pq], xe[xq]], np.r_[pbD[pq], xb[xq]], np.r_[pid[pq], xid[xq]], nt * pqu)
    tests = {}
    for k in ('PROD', 'CAND+A3', 'P5X+A3'):
        if k in arms:
            tests['%s+D vs %s' % (k, k)] = L.paired(arms[k], arms[k + '+D'])
    eD = np.concatenate([x for x, _ in rs]) if rs else np.zeros(0); bD = np.concatenate([y for _, y in rs]) if rs else np.zeros(0, bool)
    cal['bins'] = [dict(lo=lo, hi=hi, n=int(((eD > lo) & (eD <= hi)).sum()), k=int((bD & (eD > lo) & (eD <= hi)).sum()),
                        sum_est=float(eD[(eD > lo) & (eD <= hi)].sum())) for lo, hi in BINS]
    res = dict(chunks=used, n_chunks=len(used), nt=nt, p_quiet=pqu, calib=cal, arms={k: v.summary() for k, v in arms.items()}, tests=tests)
    json.dump(res, open(a.out, 'w'), indent=1, default=float)
    print('%d chunks, %d attempts; D: %s' % (len(used), nt, json.dumps({k: v for k, v in cal.items() if k != 'bins'})))
    print('  re-scored by est_D: ' + ' | '.join('(%.0e,%.0e] %d/%.2g n%d' % (x['lo'], x['hi'], x['k'], x['sum_est'], x['n']) for x in cal['bins'] if x['n']))
    for k, v in arms.items():
        print('  %-10s %s' % (k, L.fmt_arm(v.summary())))
    for k, t in tests.items():
        print('  %s: %s' % (k, L.fmt_tests(t)))


if __name__ == '__main__':
    main()
