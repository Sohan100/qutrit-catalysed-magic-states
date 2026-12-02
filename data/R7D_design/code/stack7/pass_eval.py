"""Set-2b pass-side evaluation on held-out chunks (agent R2K): production (light-shot rule W = 20) against
  W30     the light-shot rule at W = 30 (agent D),
  cat     agent C's probabilistic catalyst acceptance ported to the BB pass (k_catpass.py), W = 20,
  catW30  both.
Failures are counted from the engine fidelity (1 - F > 1e-6) with dmc_lib's 90% Poisson limits.  Volume per accepted
output: N_total * EV / N_acc, with EV the expected pass volume per attempt (t54bb.py rule: an attempt stops counting
at its first TL2 catalyst rejection; under the catalyst posterior every completed shot runs to the end of the pass).

    python3 pass_eval.py <out.json> <label> <chunk_stem>:<prod.npz>:<kcat.npz>[:<vol.json>] ...
"""
import json, os, sys
import numpy as np
for _p in ('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc'):
    sys.path.insert(0, _p)
from dmc_lib import Point

YS = (0.5, 0.3, 0.2, 0.1)
PS = (1e-5, 1e-6)


def y_at_p(pt, target):
    best = None
    n = len(pt.est)
    if not n:
        return None
    for m in np.unique(np.round(np.logspace(0, np.log10(n), 300)).astype(int)):
        r = pt.at_n(m)
        if r and r['P_hi'] <= target:
            best = r
    return best


def load(specs):
    out = dict(prod=[], cat=[], nt=0, Vp=0.0, Vc=0.0, Ve=0.0, files=[])
    for sp in specs:
        parts = sp.split(':')
        stem, fprod, fcat = parts[0], parts[1], parts[2]
        fvol = parts[3] if len(parts) > 3 else None
        zp = np.load(fprod)
        nt = int(json.load(open(stem + '.engine.json'))['agg']['shots'])
        e = 0.75 * np.minimum(zp['pwX'], .5) + np.minimum(zp['pwZ'], .5)
        w = np.maximum(zp['wX'].min(axis=1), zp['wZ'].min(axis=1))
        out['prod'].append(dict(e=e, w=w, bad=1 - zp['F'], idx=zp['idx'] + out['nt'] * 0, chunk=len(out['files'])))
        if os.path.exists(fcat):
            zc = np.load(fcat)
            if 'idx_rec' in zc.files:
                ec = 0.75 * np.minimum(zc['pwX'], .5) + np.minimum(zc['pwZ'], .5) + zc['est_cat']
                wc = np.maximum(zc['wX'].min(axis=1), zc['wZ'].min(axis=1))
                fe = (fvol[:-5] + '.earlyE.npy') if fvol else None
                early = np.load(fe)[zc['idx_rec']] if fe and os.path.exists(fe) else np.zeros(len(ec), bool)
                out['cat'].append(dict(e=ec, w=wc, bad=1 - zc['F'], early=early, chunk=len(out['files'])))
        if fvol and os.path.exists(fvol) and out['Vp'] is not None:
            v = json.load(open(fvol))
            out['Vp'] += nt * v['EV_rounds_prod']; out['Vc'] += nt * v['EV_rounds_cat']
            out['Ve'] = out.get('Ve', 0.0) + nt * v['EV_rounds_catE']
        else:
            out['Vp'] = out['Vc'] = out['Ve'] = None
        out['nt'] += nt
        out['files'].append(os.path.basename(stem))
    return out


def rules(d):
    E = {}
    ep = np.concatenate([x['e'] for x in d['prod']]); wp = np.concatenate([x['w'] for x in d['prod']])
    bp = np.concatenate([x['bad'] for x in d['prod']])
    if d['cat']:
        ec = np.concatenate([x['e'] for x in d['cat']]); wc = np.concatenate([x['w'] for x in d['cat']])
        bc = np.concatenate([x['bad'] for x in d['cat']]); el = np.concatenate([x['early'] for x in d['cat']])
    else:
        ec = wc = bc = np.zeros(0); el = np.zeros(0, bool)
    nP, nC = len(ep), len(ec)
    # one vector over production-ok shots followed by recovered shots (disjoint populations)
    bad = np.concatenate([bp, bc])
    for name, W, withcat in (('prod', 20, 0), ('W30', 30, 0), ('cat', 20, 1), ('catW30', 30, 1), ('catE', 20, 2),
                             ('catEW30', 30, 2)):
        e1 = np.where(wp <= W, ep, np.inf)
        e2 = np.where(wc <= W, ec, np.inf) if withcat else np.full(nC, np.inf)
        if withcat == 2:
            e2 = np.where(el, np.inf, e2)
        E[name] = np.concatenate([e1, e2])
    return E, bad


def row(r, V):
    if r is None:
        return None
    d = dict(n_acc=r['n_acc'], Y=r['A'], k=r['k'], P=r['P'], P_lo=r['P_lo'], P_hi=r['P_hi'], cut=r['cut'])
    d['V'] = (V / r['n_acc']) if V else None
    return d


def main():
    out_json, label = sys.argv[1], sys.argv[2]
    d = load(sys.argv[3:])
    E, bad = rules(d)
    nt = d['nt']
    res = dict(label=label, files=d['files'], N_total=nt, rules={}, paired={})
    for name, est in E.items():
        pt = Point(est, bad, nt)
        V = d['Ve'] if name.startswith('catE') else (d['Vc'] if name.startswith('cat') else d['Vp'])
        rr = dict(loosest=row(pt.all(), V))
        for Y in YS:
            rr['Y%g' % Y] = row(pt.at_yield(Y), V)
        for t in PS:
            rr['P%g' % t] = row(y_at_p(pt, t), V)
        res['rules'][name] = rr
    fail = bad > 1e-6
    base = np.isfinite(E['prod'])
    for name in ('W30', 'cat', 'catW30', 'catE', 'catEW30'):
        a = np.isfinite(E[name])
        res['paired'][name] = dict(acc_base=int(base.sum()), acc_cand=int(a.sum()), gained=int((a & ~base).sum()),
                                   lost=int((base & ~a).sum()), fail_gained=int((a & ~base & fail).sum()),
                                   fail_lost=int((base & ~a & fail).sum()), fail_base=int((base & fail).sum()),
                                   fail_cand=int((a & fail).sum()))
        # at the production loosest yield: the candidate's tightest cut with the same number accepted
        n0 = int(base.sum())
        if n0 and a.sum() >= n0:
            cut = np.sort(E[name][a])[n0 - 1]
            sel = a & (E[name] <= cut)
            res['paired'][name].update(at_prod_yield=dict(n=int(sel.sum()), fail=int((sel & fail).sum()),
                                                          fail_base=int((base & fail).sum())))
    json.dump(res, open(out_json, 'w'), indent=1, default=float)
    print('== %s: %d chunks, N_total %d' % (label, len(d['files']), nt))
    for name, rr in res['rules'].items():
        s = []
        for key in ['loosest'] + ['Y%g' % y for y in YS] + ['P%g' % t for t in PS]:
            r = rr.get(key)
            if r is None:
                s.append('%s -' % key); continue
            pp = ('<%.1e' % r['P_hi']) if r['k'] == 0 else ('%.1e[%.0e,%.0e]' % (r['P'], r['P_lo'], r['P_hi']))
            s.append('%s Y%.4f P%s k%d V%s' % (key, r['Y'], pp, r['k'], ('%.3g' % r['V']) if r['V'] else '-'))
        print('  %-7s %s' % (name, ' | '.join(s)))
    for name, pr in res['paired'].items():
        print('  paired %s: %s' % (name, pr))


if __name__ == '__main__':
    main()
