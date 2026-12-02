"""Pool the census results, compare Y = exp(-B p) with the measured Y_max of ana.py, write census.json.

    python3 aggregate.py

Reads census/res/<name>_<noise>.json, runs code/ana.py --json census/ana_snapshot.json for the measured yields, and
counts the pairs of accepted single faults whose tolerated catalyst deviations land in two different slots of one
check series (rejected together by accept_matrix2 although each is accepted alone). That count gives a second-order
coefficient C_pair (-ln Y = B p + C p^2) for comparison with the C fitted from the data.
"""
import glob, gzip, json, math, os, subprocess, sys
from collections import defaultdict
import numpy as np

BASE = '@QCAT_ROOT@'
if not os.path.isdir(BASE):
    BASE = os.path.expanduser('~/LBL/handoff/qcat')
P = BASE + '/root/home/claude/work/protosim'
L = BASE + '/data/LADDER'
CEN = L + '/census'
sys.path.insert(0, P)
os.chdir(P)
from post.softcat import CatalystSeries  # noqa: E402

NAMES = ['o5c33', 'o7c33', 'o9c33', 'o7c35', 'o7c53', 'o7c53_g5']
NOISES = ['SD6', 'SI1000']
PGRID = [1e-4, 2e-4, 3e-4, 5e-4, 7e-4, 1e-3, 1.5e-3, 2e-3, 3e-3, 5e-3, 1e-2]


def pair_coefficient(name, noise, res):
    """C_pair = sum over pairs of accepted faults with deviations in different slots of one catalyst check series
    of r_f r_f' / p^2 (each fault's slot pattern from its first accepted sample)."""
    pir = '%s/pir/%s/%s_%s_0.001.pir' % (L, name, name, noise)
    cs = CatalystSeries(pir)
    ks = {}
    for key, ds in cs.series.items():
        for s, d in enumerate(ds):
            ks[d] = (key, s)
    fz = np.load('%s/res/%s_%s.faults.npz' % (CEN, name, noise))
    rf = {(int(l), int(k)): float(r) for l, k, r in zip(fz['loc'], fz['k'], fz['rf'])}
    acc_frac = {(int(l), int(k)): 1 - n / s for l, k, n, s in zip(fz['loc'], fz['k'], fz['nrej'], fz['S'])}
    pat = {}
    var = 0
    with gzip.open('%s/res/%s_%s.acc.jsonl.gz' % (CEN, name, noise), 'rt') as fh:
        for line in fh:
            l, k, s = line.split(' ', 2)
            f = (int(l), int(k))
            d = json.loads(s)
            pp = frozenset(ks[x] for x in d.get('det', []) if x in ks)
            if f in pat:
                if pat[f] != pp:
                    var += 1
                continue
            pat[f] = pp
    p = res['p_circuit']
    # group the accepted faults with deviations by pattern; a pair of patterns conflicts iff some series has a
    # deviation in both at different slots
    faults = [(f, pp) for f, pp in pat.items() if pp]
    w = {f: rf[f] / p * acc_frac[f] for f, _ in faults}
    W = defaultdict(float)
    for f, pp in faults:
        W[pp] += w[f]

    def conflict(a, b):
        da = dict(a)
        return any(key in da and da[key] != s for key, s in b)

    pats = list(W)
    C = 0.0
    npairs = 0
    for i in range(len(pats)):
        for j in range(i + 1, len(pats)):
            if conflict(pats[i], pats[j]):
                C += W[pats[i]] * W[pats[j]]
                npairs += 1
    # two Paulis of one location never occur together: remove same-location conflicting pairs
    byloc = defaultdict(list)
    for f, pp in faults:
        byloc[f[0]].append((f, pp))
    for l, fs in byloc.items():
        for i in range(len(fs)):
            for j in range(i + 1, len(fs)):
                if conflict(fs[i][1], fs[j][1]):
                    C -= w[fs[i][0]] * w[fs[j][0]]
    wdev = sum(w.values())
    return dict(C_pair=C, n_faults_with_deviation=len(faults), weight_with_deviation=wdev, n_patterns=len(pats),
                n_conflicting_pattern_pairs=npairs, pattern_varies_between_samples=var)


def main():
    res = {}
    for n in NAMES:
        for z in NOISES:
            f = '%s/res/%s_%s.json' % (CEN, n, z)
            if os.path.exists(f):
                res[(n, z)] = json.load(open(f))
    snap = CEN + '/ana_snapshot.json'
    subprocess.run([sys.executable, L + '/code/ana.py', '--json', snap], check=True, stdout=subprocess.DEVNULL)
    meas = json.load(open(snap))
    out = dict(points={}, method='see CENSUS.md', p_grid=PGRID)
    for (n, z), r in res.items():
        B = r['B']
        pts = []
        for key, m in sorted(meas.items(), key=lambda kv: kv[1]['p']):
            if m['name'] != n or m['noise'] != z:
                continue
            p, N = m['p'], m['N']
            Y = m['db'][0]['Y']
            Yp = math.exp(-B * p)
            sY = math.sqrt(max(Y * (1 - Y), 1e-300) / N)
            nacc = round(Y * N)
            # ln Y error from the binomial count (Poisson when few are kept)
            slnY = math.sqrt((1 - Y) / max(nacc, 1))
            Cp = (-math.log(Y) - B * p) / p ** 2 if Y > 0 else float('nan')
            pts.append(dict(p=p, N=N, chunks=m['chunks'], Y_meas=Y, Y_meas_err=sY, Y_pred=Yp, rel_dev=Y / Yp - 1,
                            rel_dev_err=sY / Yp, z=(Y - Yp) / sY if sY > 0 else float('nan'),
                            minus_lnY_over_p=-math.log(Y) / p if Y > 0 else float('nan'), C_p=Cp,
                            C_p_err=slnY / p ** 2))
        fit = None
        if pts:
            ws = [1 / q['C_p_err'] ** 2 for q in pts]
            C = sum(w * q['C_p'] for w, q in zip(ws, pts)) / sum(ws)
            sC = 1 / math.sqrt(sum(ws))
            chi0 = sum(((-math.log(q['Y_meas']) - B * q['p']) / (q['C_p_err'] * q['p'] ** 2)) ** 2 for q in pts)
            chiC = sum(((q['C_p'] - C) / q['C_p_err']) ** 2 for q in pts)
            fit = dict(C=C, C_err=sC, chi2_first_order=chi0, chi2_with_C=chiC, ndf=len(pts))
        try:
            pc = pair_coefficient(n, z, r)
        except FileNotFoundError:
            pc = None
        pred = {('%g' % p): math.exp(-B * p) for p in PGRID}
        pred2 = None
        if fit is not None:
            pred2 = {('%g' % p): math.exp(-B * p - fit['C'] * p * p) for p in PGRID}
        # second-order coefficient from the two-fault runs (strat2.py), not fitted to the yield data
        s2f = '%s/res/%s_%s.strat2.json' % (CEN, n, z)
        s2 = json.load(open(s2f)) if os.path.exists(s2f) else None
        pred_s2 = None
        if s2 is not None:
            C2 = s2['C']
            pred_s2 = {('%g' % p): math.exp(-B * p - C2 * p * p) for p in PGRID}
            for q in pts:
                y2 = math.exp(-B * q['p'] - C2 * q['p'] ** 2)
                q['Y_pred_2nd'] = y2
                q['rel_dev_2nd'] = q['Y_meas'] / y2 - 1
                q['z_2nd'] = (q['Y_meas'] - y2) / q['Y_meas_err'] if q['Y_meas_err'] > 0 else float('nan')
        d = {k: r[k] for k in ('B', 'B_stderr', 'by_role', 'by_stage', 'stage_role', 'by_reason_exclusive',
                                'by_reason_any', 'by_op', 'nloc', 'nfaults', 'sum_rate_over_p',
                                'faults_accepted_always', 'faults_rejected_always', 'faults_mixed',
                                'accepted_fault_weight', 'samples', 'n_mixed_first', 'stage_bounds', 'q')}
        d.update({k: r[k] for k in ('refine_samples', 'refine_locations', 'refine_faults', 'n_mixed_after')
                  if k in r})
        sf = r['safety']
        d['safety'] = {k: sf[k] for k in sf if k != 'fails'}
        d['safety']['fails'] = sf['fails'][:20]
        skf = '%s/res/%s_%s.stratk.json' % (CEN, n, z)
        sk = json.load(open(skf)) if os.path.exists(skf) else None
        if sk is not None:
            d['stratified'] = dict(kmax=sk['kmax'], shots_per_k=sk['shots_per_k'], Y=sk['Y'],
                                   A=[(x['k'], x['A'], x['A_err']) for x in sk['A']])
            for q in pts:
                y = sk['Y'].get('%g' % q['p'])
                if y:
                    q['Y_stratified'] = y['Y']
                    q['Y_stratified_err'] = y['Y_err']
                    q['z_stratified'] = (q['Y_meas'] - y['Y']) / math.hypot(q['Y_meas_err'], y['Y_err'])
        d.update(Y_pred=pred, Y_pred_with_C=pred2, Y_pred_with_C_two_fault=pred_s2, measured=pts,
                 second_order_fit=fit, pair_estimate=pc,
                 second_order_two_fault=({k: s2[k] for k in ('C', 'C_err', 'C_pairs', 'C_self', 'shots', 'E_X',
                                                             'E_X_err', 'n_new_reject', 'n_rescue', 'by_reason',
                                                             'top_mechanisms', 'Lambda2_coef')} if s2 else None))
        out['points']['%s_%s' % (n, z)] = d
    json.dump(out, open(CEN + '/census.json', 'w'), indent=1)
    for k, d in out['points'].items():
        print('%-16s B %8.2f  acc faults %6d rej %6d mixed %d  safety fails %d max1-F %.2g  C_pair %s' % (
            k, d['B'], d['faults_accepted_always'], d['faults_rejected_always'], d['faults_mixed'],
            d['safety']['n_fail'], d['safety']['max_infid'],
            ('%.0f' % d['pair_estimate']['C_pair']) if d['pair_estimate'] else '-'))
        for q in d['measured']:
            print('    p %-7g N %8d  Y %.5f +- %.5f  pred %.5f  rel %+.4f +- %.4f  z %+.1f  C_p %.0f +- %.0f' % (
                q['p'], q['N'], q['Y_meas'], q['Y_meas_err'], q['Y_pred'], q['rel_dev'], q['rel_dev_err'], q['z'],
                q['C_p'], q['C_p_err']))
        if d['second_order_fit']:
            f = d['second_order_fit']
            print('    C fit %.0f +- %.0f, chi2 first order %.1f / %d, with C %.1f' % (f['C'], f['C_err'],
                  f['chi2_first_order'], f['ndf'], f['chi2_with_C']))
        if d.get('stratified'):
            print('    stratified' + ''.join('  p %g: Y %.5f +- %.5f z %+.1f' % (q['p'], q['Y_stratified'],
                  q['Y_stratified_err'], q['z_stratified']) for q in d['measured'] if 'Y_stratified' in q))
        if d['second_order_two_fault']:
            s = d['second_order_two_fault']
            print('    C two-fault %.0f +- %.0f' % (s['C'], s['C_err']) + ''.join(
                '  p %g: rel %+.4f z %+.1f' % (q['p'], q['rel_dev_2nd'], q['z_2nd']) for q in d['measured']))


if __name__ == '__main__':
    main()
