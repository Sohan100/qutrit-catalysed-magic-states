"""Reviewer: recompute pass72b production numbers from the chunk files, independent of score72.py and extra72b.py.

For every point: attempts, catalyst-accepted, yield, P and failures at the loosest cut, F of the failures, the true
class of every failure, first-stage misses under rules a and b with their full gaps, the class of the unforced
Tesseract decode that stage1b.py ran on every accepted shot (beam 8, two orders) against the truth, and a list of all
failures with chunk, row, shot index, events, gaps and stage features.

    python verify72b.py <prod dir> <out json>
"""
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.decoders import fidelity  # noqa: E402

DB = 10.0 / np.log(10.0)
FAIL = 1e-6


def true_class(psi, a0, b0):
    """class c = c0 + 2 c1 whose correction gives the highest F, and that F, for each row."""
    Fs = np.stack([fidelity(psi, a0 ^ (c & 1), b0 ^ (c >> 1)) for c in range(4)], axis=1)
    return Fs.argmax(axis=1), Fs.max(axis=1), Fs


def main():
    pdir, jout = sys.argv[1], sys.argv[2]
    res = {}
    for noise, p in (('SD6', '0.0005'), ('SD6', '0.001'), ('SI1000', '0.0005'), ('SI1000', '0.001')):
        N = 0
        acc = 0
        cols = {k: [] for k in ('F', 'fa', 'fb', 'full', 'g1', 'tcl', 'chat', 'ctrue', 'Fbest', 'nev', 'nevx',
                                'nevz', 'its0', 'its1', 'nconv0', 'nconv1', 'chunk', 'row', 's', 'low1', 'gflag')}
        for f in sorted(glob.glob(os.path.join(pdir, 'p72b.%s.%s.s*.dec.npz' % (noise, p)))):
            stem = f[:-8]
            z = np.load(f)
            N += int(z['n_total'])
            F = z['F']
            S = len(F)
            acc += S
            st = np.load(stem + '.stage1.npz')
            fa = st['flag'].astype(bool)
            sb = np.load(stem + '.stage1b.npz')
            fb = fa | sb['disagree'].astype(bool)
            full = np.full(S, np.nan)
            gflag = np.full(S, np.nan)
            for x in ('.gap.npz', '.gapb.npz', '.failgap.npz', '.valgap.npz'):
                if os.path.exists(stem + x):
                    g = np.load(stem + x)
                    full[g['rows']] = g['gap'] * DB
                    if x in ('.gap.npz', '.gapb.npz'):
                        gflag[g['rows']] = g['gap'] * DB
            g1 = np.full(S, np.nan)
            g1[st['rows']] = st['g1']
            low1 = np.zeros(S, dtype=int)
            low1[st['rows']] = np.asarray(st['low1']).sum(axis=1)
            chat = z['pred'][:, 0].astype(int) + 2 * z['pred'][:, 1].astype(int)
            ct, Fb, _ = true_class(z['psi'], z['a0'], z['b0'])
            # GARI F must equal the F of its own class
            cols['F'].append(F); cols['fa'].append(fa); cols['fb'].append(fb); cols['full'].append(full)
            cols['g1'].append(g1); cols['tcl'].append(sb['tclass'].astype(int)); cols['chat'].append(chat)
            cols['ctrue'].append(ct); cols['Fbest'].append(Fb); cols['nev'].append(z['nev'])
            cols['nevx'].append(z['nevx']); cols['nevz'].append(z['nevz'])
            cols['its0'].append(z['its'][:, 0]); cols['its1'].append(z['its'][:, 1])
            cols['nconv0'].append(z['nconv'][:, 0]); cols['nconv1'].append(z['nconv'][:, 1])
            cols['chunk'].append(np.full(S, int(stem.split('.s')[-1]))); cols['row'].append(np.arange(S))
            cols['s'].append(z['s']); cols['low1'].append(low1); cols['gflag'].append(gflag)
        c = {k: np.concatenate(v) for k, v in cols.items()}
        F = c['F']
        fail = (1 - F) > FAIL
        tfail = c['tcl'] != c['ctrue']
        amb = c['Fbest'] < 1 - FAIL
        # calibration of the full gap on the flagged shots (all have a full gap): expected failures from the gap
        gf = c['gflag']
        m = np.isfinite(gf)
        bins = [-1e9, 0, 10, 20, 30, 40, 1e9]
        calib = []
        for lo, hi in zip(bins[:-1], bins[1:]):
            sel = m & (gf >= lo) & (gf < hi)
            exp = float((1.0 / (1.0 + 10 ** (gf[sel] / 10.0))).sum())
            calib.append(dict(bin=[lo, hi], n=int(sel.sum()), fail=int((fail & sel).sum()), expected=round(exp, 2)))
        out = dict(point='%s %s' % (noise, p), attempts=N, accepted=int(acc), yield_=acc / N,
                   P_loose=float(np.mean(1 - F)), failures=int(fail.sum()),
                   F_fail_counts={str(k): int(v) for k, v in zip(*np.unique(np.round(F[fail], 3), return_counts=True))},
                   true_class_ambiguous=int(amb.sum()),
                   gari_class_vs_truth=int((c['chat'] != c['ctrue']).sum()),
                   tess_beam8_failures=int(tfail.sum()), tess_fail_and_gari_fail=int((tfail & fail).sum()),
                   tess_only=int((tfail & ~fail).sum()), gari_only=int((fail & ~tfail).sum()),
                   flagged_a=int(c['fa'].sum()), flagged_b=int(c['fb'].sum()),
                   miss_a=int((fail & ~c['fa']).sum()), miss_b=int((fail & ~c['fb']).sum()),
                   miss_b_fullgaps=sorted(np.round(c['full'][fail & ~c['fb']], 1).tolist()),
                   miss_b_cheapgaps=sorted(np.round(c['g1'][fail & ~c['fb']], 1).tolist()),
                   miss_b_low1=c['low1'][fail & ~c['fb']].tolist(),
                   fail_gap_ge30=int((fail & (c['full'] >= 30)).sum()),
                   fail_gap_ge30_list=sorted(np.round(c['full'][fail & (c['full'] >= 30)], 1).tolist()),
                   fail_fullgap_quantiles=np.round(np.nanpercentile(c['full'][fail], [0, 25, 50, 75, 90, 100]), 1).tolist(),
                   calib_flagged=calib)
        fl = []
        for i in np.flatnonzero(fail):
            fl.append(dict(chunk=int(c['chunk'][i]), row=int(c['row'][i]), s=int(c['s'][i]), F=round(float(F[i]), 4),
                           chat=int(c['chat'][i]), ctrue=int(c['ctrue'][i]), tcl=int(c['tcl'][i]),
                           full=round(float(c['full'][i]), 2), g1=round(float(c['g1'][i]), 1),
                           fa=bool(c['fa'][i]), fb=bool(c['fb'][i]), nev=int(c['nev'][i]), nevx=int(c['nevx'][i]),
                           nevz=int(c['nevz'][i]), its=[int(c['its0'][i]), int(c['its1'][i])],
                           nconv=[int(c['nconv0'][i]), int(c['nconv1'][i])], low1=int(c['low1'][i])))
        out['fail_list'] = fl
        # event counts of all accepted shots, for comparison
        out['nev_quantiles_all'] = np.percentile(c['nev'], [5, 50, 95]).tolist()
        out['nevx_quantiles_all'] = np.percentile(c['nevx'], [5, 50, 95]).tolist()
        res[out['point']] = out
        print(json.dumps({k: v for k, v in out.items() if k != 'fail_list'}), flush=True)
    json.dump(res, open(jout, 'w'), indent=1)


if __name__ == '__main__':
    main()
