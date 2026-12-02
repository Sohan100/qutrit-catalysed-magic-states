"""results.jsonl -> results.csv (and decoder_comparison.csv).

results.csv: rows with the same (code, noise, p, rounds, basis, decoder) are pooled over runs (independent
samples), best decoder per code only.  results_all_decoders.csv: every decoder, pooled only within one tag
(so a 'cmp' row holds exactly the shots every decoder of that comparison saw).
LER per round = 1 - (1 - P_L)^(1/rounds), P_L = shots with any of the k observables wrong / shots.
Interval: Wilson 95% on P_L, mapped to per round; with 0 errors the upper end is the one-sided 95% bound.
P_anydet_round_* = mean over cycles r = 1..rounds-1 of the fraction of shots with at least one detection event in
cycle r (all = Z and X detectors, Z = Z detectors only).  P_silent_* = fraction of shots with no detection event
anywhere in the experiment (all detectors including the final data-derived ones; Z = Z detectors only).
"""
import sys
sys.dont_write_bytecode = True
import csv
import json
import math
import os
from collections import OrderedDict

HERE = os.path.dirname(os.path.abspath(__file__))

# decoder used for the full grids (chosen from the comparison runs, see REPORT.md)
BEST = {72: 'bposd:osd_order=10,max_iter=10000', 90: 'bposd:osd_order=10,max_iter=10000',
        144: 'bposd:osd_order=10'}


def wilson(k, n, z=1.96):
    if n == 0:
        return 0.0, 1.0
    if k == 0:
        return 0.0, 1 - 0.05 ** (1.0 / n)
    ph = k / n
    den = 1 + z * z / n
    c = (ph + z * z / (2 * n)) / den
    h = z * math.sqrt(ph * (1 - ph) / n + z * z / (4 * n * n)) / den
    return max(0.0, c - h), min(1.0, c + h)


def per_round(P, r):
    return 1 - (1 - P) ** (1.0 / r)


def load(path=os.path.join(HERE, 'results.jsonl'), by_tag=False):
    groups = OrderedDict()
    for line in open(path):
        if not line.strip():
            continue
        d = json.loads(line)
        d.setdefault('basis', 'Z')
        key = (d['code'], d['noise'], d['p'], d['rounds'], d['basis'], d['decoder']) + ((d['tag'],) if by_tag else ())
        g = groups.get(key)
        if g is None:
            g = groups[key] = dict(d)
            g['tags'] = {d['tag']}
            continue
        for f in ('shots', 'errors', 'obs0_errors', 'decoder_calls', 'decode_seconds', 'bp_converged',
                  'silent_all', 'silent_z', 'z_det_events', 'wall_seconds'):
            g[f] += d[f]
        g['any_det_cycle_all'] = [a + b for a, b in zip(g['any_det_cycle_all'], d['any_det_cycle_all'])]
        g['any_det_cycle_z'] = [a + b for a, b in zip(g['any_det_cycle_z'], d['any_det_cycle_z'])]
        g['tags'].add(d['tag'])
    return groups


def row(g):
    n, r = g['shots'], g['rounds']
    k = g['errors']
    P = k / n
    lo, hi = wilson(k, n)
    ss = r - 1
    pa = sum(g['any_det_cycle_all'][1:]) / (ss * n) if ss > 0 else float('nan')
    pz = sum(g['any_det_cycle_z'][1:]) / (ss * n) if ss > 0 else float('nan')
    return OrderedDict(
        code=g['code'], noise=g['noise'], p=g['p'], rounds=r, basis=g['basis'], decoder=g['decoder'], shots=n, errors=k,
        P_L=P, LER_per_round=per_round(P, r), LER_lo=per_round(lo, r), LER_hi=per_round(hi, r),
        obs0_errors=g['obs0_errors'],
        P_anydet_round_all=pa, P_anydet_round_Z=pz,
        P_silent_all=g['silent_all'] / n, P_silent_Z=g['silent_z'] / n,
        mean_Z_det_events=g['z_det_events'] / n,
        ms_per_shot=1000 * g['decode_seconds'] / n,
        ms_per_decoder_call=1000 * g['decode_seconds'] / max(1, g['decoder_calls']),
        bp_conv_frac=g['bp_converged'] / max(1, g['decoder_calls']),
        tags='+'.join(sorted(g['tags'])))


def main():
    rows = [row(g) for g in load().values()]
    rows.sort(key=lambda x: (x['code'], x['noise'], x['basis'], x['rounds'], x['decoder'], x['p']))
    rows_t = [row(g) for g in load(by_tag=True).values()]
    rows_t.sort(key=lambda x: (x['tags'], x['code'], x['noise'], x['basis'], x['rounds'], x['p'], x['decoder']))
    best = dict(BEST)
    with open(os.path.join(HERE, 'results.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for x in rows:
            if x['decoder'] == best[x['code']]:
                w.writerow(x)
    with open(os.path.join(HERE, 'results_all_decoders.csv'), 'w', newline='') as f:
        w = csv.DictWriter(f, fieldnames=list(rows_t[0].keys()))
        w.writeheader()
        for x in rows_t:
            w.writerow(x)
    for x in rows:
        print('%4d %-6s %s %7.1e r=%2d %-45s %9d %5d  LER/r %.2e [%.2e,%.2e]  any/r %.3f  silent %.2e  %.2f ms' % (
            x['code'], x['noise'], x['basis'], x['p'], x['rounds'], x['decoder'], x['shots'], x['errors'], x['LER_per_round'],
            x['LER_lo'], x['LER_hi'], x['P_anydet_round_all'], x['P_silent_all'], x['ms_per_shot']))


if __name__ == '__main__':
    main()
