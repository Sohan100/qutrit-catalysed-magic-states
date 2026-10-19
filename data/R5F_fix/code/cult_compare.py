"""R5F: compare laptop (Windows) cultivation chunks with the cloud chunks of the same point (same physics, other random
stream): rates per attempt (binomial z), gap distribution (two-sample KS), failures 1 - F > 1e-6 per accepted shot.
    python3 cult_compare.py <noise> <d1> <p> <laptop npz> [...] -- <cloud npz> [...]"""
import sys
import numpy as np
from scipy.stats import ks_2samp, binomtest
a = sys.argv[1:]
noise, d1, p = a[0], a[1], a[2]
k = a.index('--')
A, B = a[3:k], a[k + 1:]
def pool(fs):
    out = dict(n=0, gap=[], bad=[], ntau=0, pre=0, exacc=0)
    for f in fs:
        z = np.load(f, allow_pickle=True)
        out['n'] += int(z['n_total']); out['gap'].append(z['gap'].astype(float)); out['bad'].append(1 - z['F'])
        out['ntau'] += int(z['n_tau_shots']); out['pre'] += int(z['n_prefilter_pass']); out['exacc'] += int(z['n_exact_accepted'])
    out['gap'] = np.concatenate(out['gap']); out['bad'] = np.concatenate(out['bad'])
    return out
L, C = pool(A), pool(B)
print('%s d1=%s p=%s  laptop %d attempts (%d files), cloud %d attempts (%d files)' % (noise, d1, p, L['n'], len(A), C['n'], len(B)))
def rate(name, kl, kc, nl, nc):
    pc = kc / nc
    exp = nl * pc
    sd = np.sqrt(nl * pc * (1 - pc) + (nl / nc) ** 2 * nc * pc * (1 - pc))
    print('  %-22s laptop %.5f (%d/%d)  cloud %.5f (%d/%d)  z = %+.2f' % (name, kl / nl, kl, nl, pc, kc, nc, (kl - exp) / sd if sd else 0))
rate('accepted / attempt', len(L['gap']), len(C['gap']), L['n'], C['n'])
rate('T-touched / attempt', L['ntau'], C['ntau'], L['n'], C['n'])
rate('prefilter pass', L['pre'], C['pre'], L['n'], C['n'])
rate('exact accepted', L['exacc'], C['exacc'], L['n'], C['n'])
ks = ks_2samp(L['gap'], C['gap'])
print('  gap KS two-sample: D = %.4f, p = %.3g (laptop median %.2f, cloud median %.2f)' % (ks.statistic, ks.pvalue, np.median(L['gap']), np.median(C['gap'])))
for cut in (None, 30.0, 50.0):
    sl = np.ones(len(L['gap']), bool) if cut is None else L['gap'] >= cut
    sc = np.ones(len(C['gap']), bool) if cut is None else C['gap'] >= cut
    kl, kc = int((L['bad'][sl] > 1e-6).sum()), int((C['bad'][sc] > 1e-6).sum())
    nl, nc = int(sl.sum()), int(sc.sum())
    if kl + kc:
        t = binomtest(kl, kl + kc, nl / (nl + nc))
        pv = t.pvalue
    else:
        pv = 1.0
    print('  failures per accepted%s: laptop %d/%d, cloud %d/%d, conditional binomial p = %.3g' % (
        '' if cut is None else ' (gap >= %g dB)' % cut, kl, nl, kc, nc, pv))
