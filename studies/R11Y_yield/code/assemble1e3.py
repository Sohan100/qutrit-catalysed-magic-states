"""R11Y scoreboard at SI1000 p = 1e-3 (per attempt, end to end, 11x11): candidate (PC + SF0, held-out 104002+), current
design (R10A2's held-out 1.6M + R11Y's 104001), cultivation d1 = 3 (quoted rows; matched-yield counts derived from k
and P, approximate).  Writes data/score_1e3.json.
    python3 assemble1e3.py [candidate hist json] """
import sys, json, glob, os
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/R11Y_yield/code')
import sb
R = '@QCAT_ROOT@/studies/R11Y_yield'
cand = json.load(open(sys.argv[1] if len(sys.argv) > 1 else R + '/data/histSF0_P_1e3.json'))
base = json.load(open(R + '/data/hist_P_1e3.json'))
cur = [json.load(open('@QCAT_ROOT@/studies/R10A_si1000g/data/hist_s10qc_flip1x_heldout.json')), json.load(open(R + '/data/hist_cur_104001.json'))]
A = 'grow:ZM+C'
def pool(Hs):
    b = {}
    for H in Hs:
        for k, v in sb.bins_of(H, A).items():
            e = b.setdefault(k, [0, 0, 0.0]); e[0] += v[0]; e[1] += v[1]; e[2] += v[2]
    return b, sum(H['n_total'] for H in Hs), sum(H['arms'][A]['V'] for H in Hs)
out = {}
Ys = (0.229, 0.258, 0.292, 0.30, 0.346, 0.35, 0.40, 0.4016, 0.411, 0.42)
for nm, Hs in (('candidate PC+SF0', [cand]), ('PC only (no soft flags)', [base]), ('current s10q+flip1-X', cur)):
    b, N, V = pool(Hs)
    out[nm] = sb.table(b, N, V, nm, Ys=Ys)
# matched yield: candidate vs current (conditional binomial, one-sided H1: candidate fails less often)
c, k = out['candidate PC+SF0'], out['current s10q+flip1-X']
print('matched yield, candidate vs current:')
for y in Ys:
    a_, b_ = c['at'][y], k['at'][y]
    print('  Y %.4f: cand P %.2e (k%d of %d) | cur P %.2e (k%d of %d) | p %.3g' % (y, a_['P'], a_['k'], a_['n'], b_['P'], b_['k'], b_['n'],
          sb.cond_binom(a_['k'], a_['n'], b_['k'], b_['n'])))
# cultivation d1 = 3, SI1000 1e-3 (R9V / R10A2 rows): k44 at Y 0.411 (P <= 1e-5), k11 at Y 0.292 (P <= 3e-6)
cult = {0.411: (44, 44 / 1.0e-5), 0.292: (11, 11 / 3.0e-6)}
print('matched yield, candidate vs cultivation d1 = 3 (cultivation n derived as k / P, approximate):')
for y, (kc, nc) in cult.items():
    a_ = c['at'][y]
    print('  Y %.3f: cand P %.2e (k%d of %d, P90 %.1e) | cult ~%.1e (k%d of ~%.2gM) | p %.3g' % (y, a_['P'], a_['k'], a_['n'], a_['P90'], kc / nc, kc, nc / 1e6,
          sb.cond_binom(a_['k'], a_['n'], kc, nc)))
json.dump({k_: {kk: (vv if kk != 'at' else {str(a): b for a, b in vv.items()}) for kk, vv in v.items() if kk != 'rows'} | {'rows': {str(a): b for a, b in v['rows'].items()}} for k_, v in out.items()}, open(R + '/data/score_1e3.json', 'w'), indent=1)
