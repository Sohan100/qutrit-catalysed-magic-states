# R4V copy of R3P_posterior/code/rescore5.py with a Windows protosim path; otherwise unchanged
# Re-score the recovered shots of a Steane-catalyst chunk with posterior v5, keeping R2J's decode (pwX, pwZ, F).
#   python3 rescore5.py pir chunk.jsonl[.gz] cand.npz out.npz [list_fail_est_max]
import sys, os, json, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
for _p in ('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim'):
    if os.path.isdir(_p):
        sys.path.insert(0, _p)
sys.path.insert(0, HERE)
from post.soft import pir_det_tags
from steanepost5 import SteanePost5
from shots import load_rows

BINS = ((0, 1e-8), (1e-8, 1e-7), (1e-7, 1e-6), (1e-6, 1e-5), (1e-5, 1e-4), (1e-4, 1e-3), (1e-3, 1e-2))


def table(est, F, label):
    bad = F < 1 - 1e-6
    out = []
    for lo, hi in BINS:
        s = (est > lo) & (est <= hi)
        out.append((int(bad[s].sum()), int(s.sum()), float(est[s].sum())))
    print('%-4s ' % label + ' | '.join('(%.0e,%.0e] %d/%d/%.2g' % (lo, hi, a, b, c) for (lo, hi), (a, b, c) in zip(BINS, out)), flush=True)
    return out


def main():
    pir, shots, candf, out = sys.argv[1:5]
    lmax = float(sys.argv[5]) if len(sys.argv) > 5 else 0
    t0 = time.time()
    tags = pir_det_tags(pir); ndet = max(tags) + 1
    outer = json.load(open(pir[:-4] + '.outer.json'))
    M = SteanePost5(pir, triples=bool(int(os.environ.get('TRIPLES', '1'))))
    c = np.load(candf)
    M.set_mu({'X': c['mu_X'], 'Z': c['mu_Z']})
    print('init %.0fs, R_tot %.3g' % (time.time() - t0, M.R_tot), flush=True)
    r = load_rows(shots, ndet, len(outer['data_ids']))
    idx = c['idx_rec']
    Dr = r['D'][idx]
    del r
    C = M.SL.codes(Dr)
    keys = ('est_cat', 'p_span', 'p_shift', 'p_sil')
    res = {k: np.zeros(len(idx)) for k in keys}
    t1 = time.time()
    for k in range(len(idx)):
        info, post = M.explain5({'X': C['X'][k], 'Z': C['Z'][k]})
        for kk in keys:
            res[kk][k] = info[kk]
    estJ = 0.75 * c['pwX'] + c['pwZ'] + c['est_cat']
    est5 = 0.75 * c['pwX'] + c['pwZ'] + res['est_cat']
    F = c['F']
    print('%s: recovered %d (%.0fs)' % (os.path.basename(candf), len(idx), time.time() - t1))
    table(estJ, F, 'J4')
    table(est5, F, 'P5')
    np.savez(out, est_cat5=res['est_cat'], p_span=res['p_span'], p_shift=res['p_shift'], p_sil=res['p_sil'])
    if lmax:
        for k in np.flatnonzero((F < 1 - 1e-6) & (np.minimum(estJ, est5) <= lmax)):
            print('  FAIL k %d F %.2f estJ %.2e est5 %.2e pwX %.1e pwZ %.1e catJ %.1e | span %.1e shift %.1e sil %.1e' % (
                k, F[k], estJ[k], est5[k], c['pwX'][k], c['pwZ'][k], c['est_cat'][k], res['p_span'][k], res['p_shift'][k], res['p_sil'][k]))


main()
