# Validation of the growth chain-core estimator against direct counts (agent R8G_growth).
# A natural gforce run (w = 1) and a forced one on the same pass rows (or the same fault-free pass, --clean) estimate the
# same quantity: the rate of X-sector failures per growth shot in class G (some G3 core among the fired components),
# per gX bin.  Natural: counted failures with N3 >= 1 (Poisson 90% interval).  Forced: sum of w (1 - F) 1{fail} / n,
# turned into an expected count for the natural run's size.  Also: natural failures outside class G and the decoder's
# own estimate summed over the natural shots (0.75 / (1 + 10^(gX / 10))) per bin, for the rest.
#   python3 gval.py <natural npz> <forced npz>
import sys
import numpy as np
from scipy.stats import chi2
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.decoders import OMEGA2, fidelity
lo90 = lambda k: 0.5 * chi2.ppf(0.05, 2 * k) if k else 0.0
hi90 = lambda k: 0.5 * chi2.ppf(0.95, 2 * (k + 1))


def load(f):
    z = np.load(f)
    d = {k: z[k] for k in z.files}
    if int(z['clean']):
        psi = np.tile(np.asarray(OMEGA2, complex).reshape(1, 2), (len(d['aX']), 1))
        d['bad'] = 1 - fidelity(psi, d['aX'], np.zeros(len(d['aX']), np.uint8))
    return d


nat, frc = load(sys.argv[1]), load(sys.argv[2])
nn, nf = len(nat['w']), len(frc['w'])
fn = nat['bad'] > 1e-6; ff = frc['bad'] > 1e-6
Gn = nat['N'][:, 0] > 0
estn = 0.75 / (1 + 10 ** (nat['gX'] / 10))
print('natural %d shots (%d in class G, %.2e per shot; R3 %.3e), forced %d shots' % (nn, Gn.sum(), Gn.mean(), nat['R'][0], nf))
print('X failures, natural: %d (class G %d), forced: %d' % (fn.sum(), (fn & Gn).sum(), ff.sum()))
print(' gX bin  | natural class G k [90%%]   | forced expected (per shot) | natural not G k | decoder est not G | est in G')
edges = [0, 10, 20, 30, 40, 50, 60, 80, 1000]
for a, b in zip(edges[:-1], edges[1:]):
    mn = fn & (nat['gX'] >= a) & (nat['gX'] < b)
    k = int((mn & Gn).sum())
    mf = ff & (frc['gX'] >= a) & (frc['gX'] < b)
    e = float((frc['w'] * frc['bad'] * mf).sum() / nf)          # sum of (1 - F) per shot, class G
    kf = int(mf.sum())
    exp_k = e / 0.75 * nn                                     # expected count (1 - F = 0.75 per X failure)
    sel = (nat['gX'] >= a) & (nat['gX'] < b)
    print('%3d-%4d | %4d [%5.1f, %5.1f]          | %7.1f (%.2e, from %d)     | %4d            | %8.1f          | %6.1f' % (
        a, b, k, lo90(k), hi90(k), exp_k, e, kf, int((mn & ~Gn).sum()), estn[sel & ~Gn].sum() / 0.75,
        estn[sel & Gn].sum() / 0.75))
