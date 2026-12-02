"""R5G_set3a: s3arx (rx circuit under SI1000) against s3a (production circuit), unpaired conditional binomial tests at
fixed Y per arm (circuit change), with the adopted pass (t60b, CAND, P5X, A3) on both sides.
    python3 rx_cmp.py <out.json> --base-pir <s3a pir> --rx-pir <s3arx pir> --base <stem glob> [...] --rx <stem glob> [...]
Arms: PROD, PROD+A3, CAND+A3, P5X+A3 (P5X kept when est_cat5 < 0.02, score 0.75 pwXW + pwZ + est_cat5).
"""
import argparse
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import r5lib as L  # noqa: E402

HOME = os.path.expanduser('~')
R2J = next(p for p in ('@QCAT_ROOT@/studies/R2J_steane/code', '@QCAT_ROOT@/studies/R2J_steane/code', HOME + '/mnt/qcat/studies/R2J_steane/code')
           if os.path.isdir(p))
CAP5 = 0.02


def stems_of(globs):
    return sorted(set(f[:-12] for g in globs for f in glob.glob(g + '.engine.json')))


def arms_of(stems, pir):
    K = {k: [] for k in ('pe', 'pb', 'pq', 'pid', 'ce', 'cb', 'cq', 'cid', 'xe', 'xb', 'xq', 'xid')}
    nt = nrows = nquiet = 0; used = []; engs = []; p5 = True
    for ci, st in enumerate(stems):
        need = [st + '.cand.npz'] + sorted(glob.glob(st + '.jsonl.q*.npz'))[:1]
        if len(need) < 2 or not all(os.path.exists(f) for f in need):
            print('skip', st); continue
        z = np.load(need[1]); c = np.load(need[0])
        n = int(json.load(open(st + '.engine.json'))['agg']['shots'])
        assert len(z['F']) == int(c['n_ok'])
        pq = c['quiet_ok'].astype(bool); pid = ci * 10 ** 7 + c['idx_ok'].astype(np.int64)
        K['pe'].append(0.75 * z['pwX'] + z['pwZ']); K['pb'].append(1 - z['F']); K['pq'].append(pq); K['pid'].append(pid)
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
        nt += n; nrows += int(c['n_rows']); nquiet += int(c['n_quiet']); used.append(os.path.basename(st)); engs.append(st + '.engine.json')
    cat = lambda k, dt=float: np.concatenate(K[k]).astype(dt) if K[k] else np.zeros(0, dt)  # noqa: E731
    pe, pb, pq, pid = cat('pe'), cat('pb'), cat('pq', bool), cat('pid', np.int64)
    ce, cb, cq, cid = cat('ce'), cat('cb'), cat('cq', bool), cat('cid', np.int64)
    pqu = nquiet / nrows
    v = L.vol3(pir, engs, R2J)
    V = v['V_attempt'] * nt if v else None
    VA3 = (pqu * v['V_attempt'] + (1 - pqu) * v['V_restart']) * nt if v else None
    arms = {'PROD': L.Arm(pe, pb, pid, nt, V), 'PROD+A3': L.Arm(pe[pq], pb[pq], pid[pq], nt * pqu, VA3),
            'CAND+A3': L.Arm(np.r_[pe[pq], ce[cq]], np.r_[pb[pq], cb[cq]], np.r_[pid[pq], cid[cq]], nt * pqu, VA3)}
    if p5 and K['xe']:
        xe, xb, xq, xid = cat('xe'), cat('xb'), cat('xq', bool), cat('xid', np.int64)
        arms['P5X+A3'] = L.Arm(np.r_[pe[pq], xe[xq]], np.r_[pb[pq], xb[xq]], np.r_[pid[pq], xid[xq]], nt * pqu, VA3)
        arms['P5X'] = L.Arm(np.r_[pe, xe], np.r_[pb, xb], np.r_[pid, xid], nt, V)
    return arms, dict(chunks=used, nt=nt, p_quiet=pqu, vol=v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out'); ap.add_argument('--base', nargs='+', required=True); ap.add_argument('--rx', nargs='+', required=True)
    ap.add_argument('--base-pir', required=True); ap.add_argument('--rx-pir', required=True)
    a = ap.parse_args()
    A0, m0 = arms_of(stems_of(a.base), a.base_pir)
    A1, m1 = arms_of(stems_of(a.rx), a.rx_pir)
    res = dict(base=m0, rx=m1, arms={}, tests={})
    print('base %d chunks %d attempts P(quiet) %.4f | rx %d chunks %d attempts P(quiet) %.4f' % (
        len(m0['chunks']), m0['nt'], m0['p_quiet'], len(m1['chunks']), m1['nt'], m1['p_quiet']))
    if m0['vol'] and m1['vol']:
        print('  V_attempt %.1f -> %.1f, V_restart %.1f -> %.1f, aborted %.4f -> %.4f' % (
            m0['vol']['V_attempt'], m1['vol']['V_attempt'], m0['vol']['V_restart'], m1['vol']['V_restart'],
            m0['vol']['frac_aborted'], m1['vol']['frac_aborted']))
    for k in A0:
        if k not in A1:
            continue
        s0, s1 = A0[k].summary(), A1[k].summary()
        t = L.unpaired(A0[k], A1[k])
        res['arms'][k] = dict(base=s0, rx=s1); res['tests'][k] = t
        print('  %-8s base %s' % (k, L.fmt_arm(s0)))
        print('  %-8s rx   %s' % ('', L.fmt_arm(s1)))
        y0, y1 = s0['y_at_p'].get('1e-05'), s1['y_at_p'].get('1e-05')
        if y0 and y1 and y0.get('qr') and y1.get('qr'):
            print('  %-8s qr/state at the Y@P=1e-5 cut %.0f -> %.0f' % ('', y0['qr'], y1['qr']))
        print('  %-8s unpaired %s' % ('', L.fmt_unp(t)))
    json.dump(res, open(a.out, 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
