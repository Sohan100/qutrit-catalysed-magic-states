"""P(Y) points of the hand-off under the production 'better' rule and the joint rule, on the same shots (agent
B_handoff2).  Direct counting with c25/dmc/dmc_lib (failures 1 - F > 1e-6, 90% Poisson limits).

    python3 summ.py <out.json> <label>=<npz>[,<npz>...] ...      label: design.noise.p
Joint score: est = 0.75 min(pwX, 0.5) + min(pwZ, 0.5) + 0.75 q(gX_t) + q(gZ_t), accepted if the label check passes and
both sectors' lightest explanations weigh at most W (W = 20 as the pass, and other values for the record).
Volume per accepted output (qubit-rounds): (N_total EV_pass + sum over pass-OK shots of (Vmain + ncat V_cat) / TPR)
/ N_acc, the joint rule running every hand-off to its end (no early rejection), EV_pass from the production chunk of
the point (s2/prod <chunk>.jsonl.vol.json)."""
import glob, json, os, sys
import numpy as np
for d in ('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', os.path.expanduser('~/mnt/qcat/root/tmp/claude-0/scratch/c25/dmc')):
    if os.path.isdir(d):
        sys.path.insert(0, d)
from dmc_lib import Point

EVP = {}


# pass volume per attempt (qubit-rounds) of the production chunks s2/prod/<chunk>.jsonl.vol.json
EV_FALLBACK = {('s2k', 'SI1000', '0.001'): 1121.8299613636364, ('s2k', 'SI1000', '0.0005'): 1354.72353,
               ('s2k', 'SD6', '0.001'): 1374.31973, ('s2k', 'SD6', '0.0005'): 1506.9863033333334}


def ev_pass(design, noise, p):
    for f in sorted(glob.glob('@QCAT_ROOT@/root/tmp/claude-0/scratch/s2/prod/%s.%s.%s.s*.jsonl.vol.json' % (design, noise, p))):
        return json.load(open(f))['EV_rounds']
    return EV_FALLBACK.get((design, noise, p))


def collect(files):
    keys = ('est_pass0', 'F_pass0', 'better_est', 'better_F', 'better_Vmain', 'better_ncat', 'joint_acc0', 'joint_F',
            'joint_pwX', 'joint_pwZ', 'joint_wX', 'joint_wZ', 'est_t', 'ps_src', 'dpx0', 'cat_ok', 'jx_acc0', 'jx_pwZ',
            'jx_wZ', 'jx_F', 'dp_x')
    out = {k: [] for k in keys}
    nt = 0; vh = dict(better=0.0, joint=0.0); meta = None
    for f in files:
        z = np.load(f)
        for k in keys:
            out[k].append(z[k])
        nt += int(z['n_total'])
        vc = float(z['V_cat_ticks']); tpr = float(z['TPR'])
        vh['better'] += (z['better_Vmain'].sum() + z['better_ncat'].sum() * vc) / tpr
        vh['joint'] += len(z['idx']) * (float(z['V_main_full_ticks']) + int(z['r']) * vc) / tpr
        meta = dict(r=int(z['r']))
    o = {k: np.concatenate(v) for k, v in out.items()}
    return o, nt, vh, meta


def joint_est(o, W):
    e = 0.75 * np.minimum(o['joint_pwX'], 0.5) + np.minimum(o['joint_pwZ'], 0.5) + o['est_t']
    ok = o['joint_acc0'] & (o['joint_wX'].min(axis=1) <= W) & (o['joint_wZ'].min(axis=1) <= W)
    return np.where(ok, e, np.inf)


def jx_est(o, W):
    e = 0.75 * np.minimum(o['joint_pwX'], 0.5) + np.minimum(o['jx_pwZ'], 0.5) + o['est_t']
    ok = o['jx_acc0'] & (o['joint_wX'].min(axis=1) <= W) & (o['jx_wZ'].min(axis=1) <= W)
    return np.where(ok, e, np.inf)


def z1_est(o, W, HX):
    """joint-X+Z1: the X sector joint, the Z sector decoded by the joint model when D'_X is zero or the syndrome of one
    data Z error (one column of H_X), rejected otherwise"""
    cols = set(np.ascontiguousarray(HX.T).astype(np.uint8)[q].tobytes() for q in range(HX.shape[1]))
    dpx = o['dp_x'].astype(np.uint8)
    single = np.array([(not r.any()) or r.tobytes() in cols for r in dpx])
    e = 0.75 * np.minimum(o['joint_pwX'], 0.5) + np.minimum(o['joint_pwZ'], 0.5) + o['est_t']
    ok = o['joint_acc0'] & single & (o['joint_wX'].min(axis=1) <= W) & (o['joint_wZ'].min(axis=1) <= W)
    return np.where(ok, e, np.inf)


def outer_HX(design, noise, p):
    for d in ('@QCAT_ROOT@/root/home/claude/work/protosim/runs/pir', os.path.expanduser('~/mnt/qcat/root/home/claude/work/protosim/runs/pir')):
        f = '%s/%s_%s_%s.outer.json' % (d, design, noise, p)
        if os.path.exists(f):
            return np.array(json.load(open(f))['HX'], dtype=np.uint8)
    return None


def row(pt, r, V):
    if r is None:
        return None
    d = dict(n_acc=r['n_acc'], Y=r['A'], k=r['k'], P=r['P'], P_lo=r['P_lo'], P_hi=r['P_hi'], cut=r['cut'])
    d['V'] = V / r['n_acc'] if V else None
    return d


def y_at_p(pt, target):
    """largest yield whose 90% upper limit on P is at most target (None if never)"""
    best = None
    n = len(pt.est)
    for m in np.unique(np.round(np.logspace(0, np.log10(max(n, 1)), 200)).astype(int)):
        r = pt.at_n(m)
        if r and r['P_hi'] <= target:
            best = r
    return best


def main():
    out = {}
    for arg in sys.argv[2:]:
        label, fl = arg.split('=', 1)
        files = [f for g in fl.split(',') for f in sorted(glob.glob(g))]
        if not files:
            continue
        design, noise, p = label.split('.', 2)
        o, nt, vh, meta = collect(files)
        evp = ev_pass(design, noise, p)
        Vp = nt * evp if evp else None
        bad_b = 1 - np.nan_to_num(o['better_F'], nan=1.0)
        bad_j = 1 - np.nan_to_num(o['joint_F'], nan=1.0)
        bad_x = 1 - np.nan_to_num(o['jx_F'], nan=1.0)
        rules = {'better': (o['better_est'], bad_b, vh['better'])}
        if np.isfinite(o['est_pass0']).any():
            rules['pass'] = (o['est_pass0'], 1 - o['F_pass0'], None)
        for W in (20.0, 30.0):
            rules['jointX_W%g' % W] = (jx_est(o, W), bad_x, vh['joint'])
        HX = outer_HX(design, noise, p)
        for W in (20.0,):
            rules['jointXZ1_W%g' % W] = (z1_est(o, W, HX), bad_j, vh['joint'])
        for W in (20.0, 30.0):
            rules['jointXZ_W%g' % W] = (joint_est(o, W), bad_j, vh['joint'])
        res = dict(files=[os.path.basename(f) for f in files], N_total=nt, n_pass_ok=len(o['est_pass0']),
                   EV_pass=evp, frac=dict(src_fire=float(o['ps_src'].mean()), dpx_nonzero=float(1 - o['dpx0'].mean()),
                                          label_fail=float(1 - o['cat_ok'].mean())), rules={})
        for name, (est, bad, vhh) in rules.items():
            pt = Point(est, bad, nt)
            V = (Vp + vhh) if (Vp is not None and vhh is not None) else (Vp if name == 'pass' else None)
            rr = dict(loosest=row(pt, pt.all(), V))
            for Y in (0.3, 0.2, 0.1, 0.05, 0.03, 0.01):
                rr['Y%g' % Y] = row(pt, pt.at_yield(Y), V)
            for tgt in (1e-3, 1e-4, 1e-5, 1e-6):
                rr['P%g' % tgt] = row(pt, y_at_p(pt, tgt), V)
            res['rules'][name] = rr
        # paired comparison at the loosest cut and at equal yield: decisions and failures gained / lost
        eb = o['better_est']; ej = jx_est(o, 20.0); bad_j = bad_x
        ab = np.isfinite(eb); aj = np.isfinite(ej)
        fb = ab & (bad_b > 1e-6); fj = aj & (bad_j > 1e-6)
        res['paired'] = dict(acc_better=int(ab.sum()), acc_joint=int(aj.sum()), acc_both=int((ab & aj).sum()),
                             acc_better_only=int((ab & ~aj).sum()), acc_joint_only=int((aj & ~ab).sum()),
                             fail_better=int(fb.sum()), fail_joint=int(fj.sum()),
                             fail_joint_only=int((fj & ~fb).sum()), fail_better_only=int((fb & ~fj).sum()),
                             fail_both=int((fj & fb).sum()))
        out[label] = res
        print('== %s: %d files, N_total %d, pass-OK %d, EV_pass %s; src fire %.3f, D\'_X != 0 %.3f, label fail %.3f' % (
            label, len(files), nt, len(o['est_pass0']), evp, res['frac']['src_fire'], res['frac']['dpx_nonzero'],
            res['frac']['label_fail']))
        print('   paired: %s' % res['paired'])
        for name, rr in res['rules'].items():
            s = []
            for key in ('loosest', 'Y0.1', 'Y0.05', 'Y0.03', 'Y0.01', 'P0.001', 'P0.0001'):
                r = rr.get(key)
                if r is None:
                    s.append('%s -' % key)
                else:
                    pp = ('< %.1e' % r['P_hi']) if r['k'] == 0 else ('%.1e [%.0e,%.0e]' % (r['P'], r['P_lo'], r['P_hi']))
                    s.append('%s Y %.4f P %s k %d n %d V %s' % (key, r['Y'], pp, r['k'], r['n_acc'],
                                                              ('%.2g' % r['V']) if r['V'] else '-'))
            print('   %-12s %s' % (name, ' | '.join(s)))
    json.dump(out, open(sys.argv[1], 'w'), indent=1, default=float)


if __name__ == '__main__':
    main()
