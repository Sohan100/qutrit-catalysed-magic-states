"""R6A_decide: xfix (wide hand-over enumeration, xf6.py outputs) against the adopted dev22q growth decoder (grow:ZM+C,
off2d placement) on the campaign's p = 1e-3 chunks.  Arms and paired counts follow R3G's hotab.py (set_arrays, table):
base key = min(gX, gZM) (recovered shots also -10 log10 est_cat), xfix replaces the re-decoded sectors' weights by the
wide enumeration and the exact F of the new decision.  Failures 1 - F > 1e-6, 90% Poisson limits (dmc_lib.Point).
    python3 xtab6.py <out.json> [--xdir DIR]
Strata: campaign fresh chunks (s81001-81023), reused R2I rx chunks (s51101-26, off2d growth by R5C's rcg jobs), and the
pooled ranking over both (one operating point of the stack)."""
import argparse
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hotab6 as H  # noqa: E402

ROOTS = ('@QCAT_ROOT@', os.path.expanduser('~/mnt/qcat'))
QROOT = os.environ.get('QROOT') or next((r for r in ROOTS if os.path.isdir(r + '/studies')), '@QCAT_ROOT@')
DATA = QROOT + '/studies'
YS = (0.3, 0.25, 0.2, 0.15)
PS = (1e-5, 3e-6)


def chunks(xdir):
    out = {'fresh': [], 'reuse': []}
    W = DATA + '/R5C_campaign/dev22q_SD6_0.001'
    for f in sorted(glob.glob(W + '/points_dev22q_SD6_0.001_s*.json')):
        s = f.split('_s')[-1][:-5]
        b = 'dev22qrx.SD6.0.001.s%s' % s
        ref = '%s/%s.r2iG.npz' % (W, b)
        out['fresh'].append(dict(tag=b, ref=ref, c=ref.replace('.r2iG.npz', '.r2iC.npz'), px='%s/%s.pxf.npz' % (xdir, b),
                                 rx='%s/%s.rxf.npz' % (xdir, b)))
    WR = DATA + '/R5C_campaign/reuse/dev22q_SD6_0.001'
    for ref in sorted(glob.glob(WR + '/dev22qrx.SD6.0.001.s*.r2iG.npz')):
        b = os.path.basename(ref)[:-len('.r2iG.npz')]
        out['reuse'].append(dict(tag=b, ref=ref, c=ref.replace('.r2iG.npz', '.r2iC.npz'), px='%s/%s.pxf.npz' % (xdir, b),
                                 rx='%s/%s.rxf.npz' % (xdir, b)))
    return out


def load(c, check, info):
    z = np.load(c['ref'])
    nt = int(z['n_total'])
    have = os.path.exists(c['px']) and os.path.exists(c['rx'])
    S = [H.set_arrays(c['ref'], 'p_', None, None, c['px'] if have else None, check),
         H.set_arrays(c['ref'], 'r_', c['c'], None, c['rx'] if have else None, check)]
    if have:
        for f, pre in ((c['px'], 'p'), (c['rx'], 'r')):
            x = np.load(f)
            info['nobs_bad'] += int(x['nobs_bad'])
            info['n_sel_' + pre] += int(x['n_sel'])
            info['n_set_' + pre] += int(x['n_set'])
            info['d6max'] = max(info['d6max'], float(x['d6X']), float(x['d6Z']))
            info['RmaxX'] = max(info['RmaxX'], int(x['RmaxX']))
            info['RmaxZ'] = max(info['RmaxZ'], int(x['RmaxZ']))
    return S, nt, have


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('out')
    ap.add_argument('--xdir', default=DATA + '/R6A_decide/xfix')
    a = ap.parse_args()
    C = chunks(a.xdir)
    res = {}
    allS, allnt = [], 0
    for stratum in ('fresh', 'reuse'):
        check = []
        info = dict(nobs_bad=0, n_sel_p=0, n_sel_r=0, n_set_p=0, n_set_r=0, d6max=0.0, RmaxX=0, RmaxZ=0)
        S, nt, done, missing = [], 0, 0, []
        for c in C[stratum]:
            s, n, have = load(c, check, info)
            if not have:
                missing.append(c['tag'])
                continue
            S.append(s)
            nt += n
            done += 1
        if not S:
            res[stratum] = dict(n_chunks=0, missing=missing)
            continue
        arms = {'base': ('base', 0), 'xfix': ('xf', 0)}
        tab = H.table(S, nt, arms, ys=YS, ps=PS)
        nch = sum(s['nchg_xf'] for sets in S for s in sets)
        res[stratum] = dict(n_chunks=done, n_total=nt, missing=missing, F_check_mismatch=int(sum(check)), xf_changed=nch,
                            info=info, rows=tab)
        print('== %s: %d chunks, %d attempts, missing %d, decisions changed %d, F re-check mismatches %d, %s' % (
            stratum, done, nt, len(missing), nch, sum(check), json.dumps(info)))
        print(H.fmt(tab, ys=YS, ps=PS))
        allS += S
        allnt += nt
    if allS:
        tab = H.table(allS, allnt, {'base': ('base', 0), 'xfix': ('xf', 0)}, ys=YS, ps=PS)
        res['pooled'] = dict(n_chunks=len(allS), n_total=allnt, rows=tab)
        print('== pooled ranking: %d chunks, %d attempts' % (len(allS), allnt))
        print(H.fmt(tab, ys=YS, ps=PS))
        # strata summed (per-stratum cuts), as R4V's xfix_comb.py
        summ = {}
        for st in ('fresh', 'reuse'):
            pr = res.get(st, {}).get('rows', {}).get('xfix', {}).get('paired', {})
            for y, cc in pr.items():
                d = summ.setdefault(y, dict(k0=0, k1=0, gained=0, lost=0))
                for k in d:
                    d[k] += cc[k]
        for d in summ.values():
            d['p'] = H.sign_p(d['gained'], d['lost'])
        res['strata_summed'] = summ
        print('strata summed: ' + ' | '.join('Y%s %d->%d (+%d -%d, p=%.2g)' % (y, d['k0'], d['k1'], d['gained'], d['lost'], d['p'])
                                             for y, d in summ.items()))
    json.dump(res, open(a.out, 'w'), indent=1, default=lambda x: x.item() if isinstance(x, np.generic) else str(x))


if __name__ == '__main__':
    main()
