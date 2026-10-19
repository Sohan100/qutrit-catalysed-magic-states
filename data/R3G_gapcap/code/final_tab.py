"""R3G_gapcap final tables: the adopted growth decoder (ZM in Z, C's recovered shots, given circuits) against
  ucap m  : joint key capped by the pass-part gap at the interface hand-over u (legal gap cap), margin m dB
  xfix    : wide hand-over enumeration of the split decoders for the shots with |R| > 6 (splitwide.py)
  xfix+ucap
Counted failures (1 - F > 1e-6), 90% Poisson limits (dmc_lib.Point), paired gains and losses vs the adopted decoder,
qudit-rounds per state at P = 1e-5 (pass volume of R2I's r2iV.json + growth volume per shot entering growth).
    python3 final_tab.py <config.json> [--json out.json]"""
import argparse
import json
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hotab as H  # noqa: E402

GROWTH_QR = {'SI1000': 2285.909090909091, 'SD6': 2282.5}
YS = (0.3, 0.25, 0.2)
PS = (1e-5, 3e-6)


def vol_of(c, noise):
    vj = c['rec']['ref'].replace('.r2iG.npz', '.r2iV.json') if c.get('rec') else None
    if not vj or not os.path.exists(vj):
        return None
    v = json.load(open(vj))
    npa = len(np.load(c['prod']['ref'])['p_F' if 'p_F' in np.load(c['prod']['ref']).files else 'F'])
    if c.get('rec'):
        npa += len(np.load(c['rec']['ref'])['r_F'])
    return v['V_ab'] + v['V_rows_full'] + GROWTH_QR[noise] * npa


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('config')
    ap.add_argument('--json', default=None)
    a = ap.parse_args()
    cfg = json.load(open(a.config))
    out = {}
    for gname, chs in cfg['groups'].items():
        noise = 'SD6' if 'dev22q' in gname else 'SI1000'
        check = []
        chunks = [H.chunk_arrays(c, check) for c in chs]
        nt = sum(int(c['n_total']) for c in chs)
        vols = [vol_of(c, noise) for c in chs]
        V = sum(vols) if all(v is not None for v in vols) else None
        arms = {'ZM+C (adopted)': ('base', 0)}
        for m in cfg.get('margins', [0]):
            arms['+ gap cap u, m%g' % m] = ('ucap', m)
        have_xf = all(all('key_xf' in s for s in sets) for sets in chunks)
        if have_xf:
            arms['+ wide hand-over (xfix)'] = ('xf', 0)
            if cfg.get('margins', [0]):
                arms['+ xfix + gap cap m0'] = ('xf+ucap', 0)
            nch = sum(s['nchg_xf'] for sets in chunks for s in sets)
        res = H.table(chunks, nt, arms, ys=YS, ps=PS)
        for name, row in res.items():
            r5 = row['Y@1e-05']
            row['qr@1e-5'] = (V / r5['n_acc']) if (V is not None and r5 is not None and r5.get('n_acc')) else None
        out[gname] = dict(n_total=nt, n_chunks=len(chs), rows=res, xf_changed=(nch if have_xf else None),
                          F_check_mismatch=int(sum(check)))
        print('== %s: %d chunks, %d attempts%s' % (gname, len(chs), nt,
              (', xfix decisions changed %d, F re-check mismatches %d' % (nch, sum(check))) if have_xf else ''))
        print(H.fmt(res, ys=YS, ps=PS))
        print('   qr/state at P=1e-5: ' + ' | '.join('%s %s' % (n, '-' if r['qr@1e-5'] is None else '%.0f' % r['qr@1e-5'])
                                                    for n, r in res.items()))
    if a.json:
        json.dump(out, open(a.json, 'w'), indent=1, default=lambda x: x.item() if isinstance(x, np.generic) else str(x))


if __name__ == '__main__':
    main()
