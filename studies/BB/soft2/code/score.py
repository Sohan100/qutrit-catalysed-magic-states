"""Yield-at-P table of every score on every regenerated chunk (tie-safe cuts of score10.py, COMMON.md rules).
    python score.py [csv_out]
Scores, smaller = accepted first, inf = rejected:
  strict      production pass rule of DESIGN.md "pass" rows: load_points.load_bb, est = 0.75 min(pwX,.5) + min(pwZ,.5),
              rejected if the lighter class weight exceeds 20 nats in either sector
  prod_noW    the same est without the 20-nat light-shot rule
  <dec>       logical-gap score of a plug-in decoder, est = 0.75 q(gX) + q(gZ), q(g) = 1/(1+10^(g/10))
Also the plain logical failure rate of each decoder on all OK shots (no cut).
"""
import glob
import json
import os
import re
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common import *  # noqa

TARGETS = (1e-3, 1e-4, 1e-5, 3e-6, 1e-6)
LIGHT = ('mosd4', 'osd10_ms', 'osd20_ms')


def rows_for_chunk(tag):
    """all score rows of a chunk.  When the production decode ran on the first `cap` attempts only (bb6 'cap'), every
    score is restricted to those attempts so that all rows compare the same shots, and mosd4 is also reported on the
    whole chunk as 'mosd4@full'."""
    base = np.load('%s/%s.base.npz' % (OUT, tag))
    N = int(base['n_total'])
    nok = len(base['idx'])
    K = nok
    rows = []
    pf = '%s/%s.jsonl.bb6.npz' % (OUT, tag)
    full_rows = []
    if os.path.exists(pf):
        z = np.load(pf)
        cap = int(z['cap']) if 'cap' in z.files else 0
        K = len(z['idx'])
        assert np.array_equal(z['idx'], base['idx'][:K])
        if cap:
            N = cap
        e = 0.75 * np.minimum(z['pwX'], 0.5) + np.minimum(z['pwZ'], 0.5)
        w0X = np.min(z['wX'], axis=1)
        w0Z = np.min(z['wZ'], axis=1)
        strict = np.where((w0X <= 20) & (w0Z <= 20), e, np.inf)
        infid = 1 - z['F']
        tdec = float(z['t_dec']) / max(1, K) if 't_dec' in z.files else float('nan')
        rows.append(('strict', strict, infid, tdec, infid))
        rows.append(('prod_noW', e, infid, tdec, infid))
        rows.append(('prod+W30', np.where((w0X <= 30) & (w0Z <= 30), e, np.inf), infid, tdec, infid))
    decs = {}
    for f in sorted(glob.glob('%s/%s.dec_*.npz' % (OUT, tag))):
        name = re.search(r'\.dec_(.+)\.npz$', f).group(1)
        if '.sub' in name:
            continue
        z0 = np.load(f)
        if len(z0['sub']) != nok:
            continue
        if name == 'mosd4' and K < nok:
            full_rows.append(('mosd4@full', est_of(name, z0['gX'], z0['gZ']), 1 - z0['F'],
                              (float(z0['TX']) + float(z0['TZ'])) / nok, 1 - z0['Fplain']))
        z = {k: (z0[k][:K] if z0[k].ndim and z0[k].shape[0] == nok else z0[k]) for k in z0.files}
        z['files'] = list(z.keys())
        est = est_of(name, z['gX'], z['gZ'])
        tsh = (float(z['TX']) + float(z['TZ'])) / max(1, nok)
        rows.append((name, est, 1 - z['F'], tsh, 1 - z['Fplain']))
        if name.startswith('clu') and 'auxX' in z['files']:
            rows.append((name + '_size', z['auxX'][:, 0] + z['auxZ'][:, 0], 1 - z['F'], tsh, 1 - z['Fplain']))
        if name in LIGHT:
            # light-shot rule of the production score (lighter-class weight <= Wmax nats in both sectors)
            wl = np.maximum(z['wX'].min(axis=1), z['wZ'].min(axis=1))
            for wmax in (20, 30):
                rows.append(('%s+W%d' % (name, wmax), np.where(wl <= wmax, est, np.inf), 1 - z['F'], tsh,
                             1 - z['Fplain']))
        decs[name] = z
    # cluster-statistics score (BP+LSD with 2 BP iterations) as the confidence, mosd4 as the correction
    if 'clu2b' in decs and 'mosd4' in decs:
        c, m = decs['clu2b'], decs['mosd4']
        rows.append(('mosd4|clu2b', c['auxX'][:, 1] + c['auxZ'][:, 1], 1 - m['F'], float('nan'), 1 - m['F']))
    return N, K, rows, full_rows, int(base['n_total']), nok


def main():
    csv = sys.argv[1] if len(sys.argv) > 1 else SOFT2 + '/results.csv'
    tags = sorted(os.path.basename(f)[:-len('.base.npz')] for f in glob.glob(OUT + '/*.base.npz'))
    lines = ['noise,p,score,N_total,N_ok,ms_per_shot,fail_rate_ok_nocut,mean_infid_ok_nocut,Y_oracle,'
             'Y_loose,P_loose,k_loose,' + ','.join('Y_P%s,P_P%s,k_P%s' % (t, t, t) for t in ('1e-3', '1e-4', '1e-5', '3e-6', '1e-6'))]
    summary = {}
    for tag in tags:
        name, noise, p = tag.split('.')[0], tag.split('.')[1], float('.'.join(tag.split('.')[2:4]))
        N, nok, rows, full_rows, Nfull, nokfull = rows_for_chunk(tag)
        print('== %s  N %d  OK %d (%.4f)' % (tag, N, nok, nok / N))
        allrows = [(r, N, nok) for r in rows] + [(r, Nfull, nokfull) for r in full_rows]
        for (sname, sc, inf, tsh, inf_plain), N, nok in allrows:
            ct = cut_table(sc, inf, N, TARGETS)
            fr = float((inf_plain > FAIL).mean())
            mi = float(inf_plain.mean())
            # oracle: the best any score could do with this decoder's corrections (keep exactly the correct shots)
            yo = float((inf <= FAIL).sum()) / N
            summary.setdefault(tag, {})[sname] = dict(cut=ct, fail_rate=fr, mean_infid=mi, ms=1e3 * tsh, Y_oracle=yo)
            print('  %-10s %.2f ms/shot  plain fail %.4f  oracle Y %.4f  loose %s' % (sname, 1e3 * tsh, fr, yo,
                                                                                   fmt_cut(ct['loose'])))
            for t in TARGETS:
                print('      P<=%.0e: %s' % (t, fmt_cut(ct[t])))
            cells = [noise, '%g' % p, sname, str(N), str(nok), '%.3f' % (1e3 * tsh), '%.5f' % fr, '%.3e' % mi,
                     '%.5f' % yo,
                     '%.5f' % ct['loose']['Y'], '%.3e' % ct['loose']['P'], str(ct['loose']['k'])]
            for t in TARGETS:
                c = ct[t]
                cells += ['%.5f' % c['Y'], '%.3e' % c['P'], str(c['k'])] if c else ['0', '', '']
            lines.append(','.join(cells))
    open(csv, 'w').write('\n'.join(lines) + '\n')
    json.dump(summary, open(csv[:-4] + '.json', 'w'), indent=1, default=float)
    print('wrote', csv)


if __name__ == '__main__':
    main()
