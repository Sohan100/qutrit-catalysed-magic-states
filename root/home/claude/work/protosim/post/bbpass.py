"""Pass analysis for hypergraph outer codes (set 2): tl2s acceptance rule, per-sector posterior and complementary gap
from the round-sliced decoder (post/slicedec.py) with an exact right-class solution.

Per OK shot and sector: x0 = BP+OSD (ldpc, OSD-CS order 10) solution; the slice decoder (k = 2 free two-round
mechanisms per boundary, the two-round mechanisms of x0 always available) gives the minimum weight and the summed odds
of each observable class.  If the slice decoder finds a lighter configuration in x0's class than x0, BP+OSD was not
optimal: x0 is recomputed by integer programming (post/hypergap.py) and the shot is decoded again.  A random subset of
the shots (fraction `check`) is also decoded with the integer-programming x0, as a running check of the BP+OSD path.

    python3 post/bbpass.py <pir> <shots.jsonl> <n_total> [lam_q] [tag] [check] [limit] [masked|ok] [skip_w]
writes <shots>.<tag>.npz with keys idx, gX, gZ, pwX, pwZ, F, wX, wZ, zX, zZ (same layout as the set-3 t60 files plus
the class weights and log sums).
"""
import json
import math
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from post.softbb import SoftBB  # noqa: E402
from post.slicedec import SliceDecoder  # noqa: E402
from post.decoders import fidelity  # noqa: E402


def det_rounds(A, s, det_tick):
    d = A.dec[s]
    m = A.m[s]
    ticks = np.array([det_tick[m.det_src[dd][1]] if m.det_src[dd][0] == 'pir' else -1 for dd in d.keep])
    ut = sorted(set(t for t in ticks.tolist() if t >= 0))
    rof = {t: i for i, t in enumerate(ut)}
    return np.array([rof.get(int(t), -1) for t in ticks])


class BBPass:
    def __init__(self, pir, lam_q=3.4e-6, k=2, cmax=24, table_dir=None, verbose=True, lib_fmax=55.0, lib_gmax=35.0):
        from scipy.sparse import csr_matrix  # noqa: F401
        from ldpc import BpOsdDecoder
        self.A = A = SoftBB(pir, lam_soft=lam_q)
        wmeta = json.load(open(pir[:-4] + '.meta.json'))
        det_tick = wmeta['det_tick']
        stem = os.path.basename(pir)[:-4]
        table_dir = table_dir or '@QCAT_ROOT@/root/tmp/claude-0/scratch/s2/tables'
        os.makedirs(table_dir, exist_ok=True)
        self.sd = {}
        self.bp = {}
        self.bpa = {}
        self.aug = True
        self.seed_k = int(os.environ.get('BB_SEED_K', 1))
        self.seed_variants = os.environ.get('BB_SEED_VAR', '1') == '1'
        for s in 'XZ':
            d = A.dec[s]
            self.sd[s] = SliceDecoder(d, det_rounds(A, s, det_tick), k=k, cmax=cmax, force_x0=True, verbose=verbose,
                                      cache_path=os.path.join(table_dir, '%s_q%g_%s' % (stem, lam_q, s)))
            if lib_fmax:
                self.sd[s].build_library(f_max=lib_fmax, verbose=verbose)
                self.sd[s].g_max = lib_gmax
            # memory guards (main session): optional overrides of the slice decoder's caps
            if 'BB_PAIR_CAP' in os.environ:
                self.sd[s].pair_cap = int(float(os.environ['BB_PAIR_CAP']))
            if 'BB_STATE_CAP' in os.environ:
                self.sd[s].state_cap = int(float(os.environ['BB_STATE_CAP']))
            self.bp[s] = BpOsdDecoder(d.H.tocsr().astype(np.uint8), error_channel=list(d.p), max_iter=60,
                                      bp_method='minimum_sum', ms_scaling_factor=0.75, osd_method='osd_cs',
                                      osd_order=10)
            # wrong-class seed: BP+OSD on the check matrix with the observable row appended, targeting the class
            # opposite to x0; its multi-round mechanisms join the forced candidates of the slice decoder
            from scipy.sparse import vstack, csr_matrix
            Haug = vstack([d.H.tocsr(), csr_matrix(np.asarray(d.L, dtype=np.uint8).reshape(1, -1))]).tocsr()
            self.bpa[s] = BpOsdDecoder(Haug.astype(np.uint8), error_channel=list(d.p), max_iter=60,
                                       bp_method='minimum_sum', ms_scaling_factor=0.75, osd_method='osd_cs',
                                       osd_order=10)
        self.stats = dict(n=0, ilp_fallback={'X': 0, 'Z': 0}, check_n={'X': 0, 'Z': 0}, skipped={'X': 0, 'Z': 0},
                          seed_ok={'X': 0, 'Z': 0}, memo={'X': 0, 'Z': 0},
                          check_bad={'X': 0, 'Z': 0}, check_logpw={'X': [], 'Z': []})

    def _seed(self, s, srow, c0):
        """Wrong-class seed: a BP+OSD solution in class 1 - c0 (both classes if c0 is None), as extra forced
        mechanisms for the slice decoder."""
        if not self.aug:
            return ()
        d = self.A.dec[s]
        out = []
        for c in ((0, 1) if c0 is None else (1 - c0,)):
            e = self.bpa[s].decode(np.concatenate([srow, [c]]).astype(np.uint8))
            x = np.flatnonzero(e)
            if d.check(srow, x, c):
                out.extend(int(j) for j in x)
                self.stats['seed_ok'][s] += 1
        return out

    def _two_runs(self, sd, srow, x0, x1):
        """Slice decode with x0 forced and, if a wrong-class seed exists, again with the seed forced in place of x0;
        per class the lighter minimum and the larger log sum (each run sums a subset of the configurations, so the
        larger sum is the better lower bound)."""
        w, z = sd.decode_one(srow, x0)
        m1 = sum(1 for j in x1 if sd.mech_info[int(j)][0] == 't') if len(x1) else 0
        if self.aug and len(x1) and m1 > 12:
            self.stats['seed_skip'] = self.stats.get('seed_skip', 0) + 1
        elif self.aug and len(x1):
            k0, fv0 = sd.k, getattr(sd, 'force_variants', True)
            sd.k = self.seed_k
            sd.force_variants = self.seed_variants and m1 <= 6
            try:
                w2, z2 = sd.decode_one(srow, x1)
            finally:
                sd.k = k0
                sd.force_variants = fv0
            w = np.minimum(w, w2)
            z = np.maximum(z, z2)
        return w, z

    def decode_sector(self, s, synd, check=0.0, rng=None, skip_w=None):
        """skip_w: if the slice decoder's lightest configuration (with the BP+OSD x0 forced, or none if BP+OSD
        failed) is heavier than skip_w nats, the exact x0 is not computed: such shots are rejected by the light-shot
        rule (minimum weight <= W < skip_w) whatever the exact solution is, unless the exact minimum is more than
        skip_w - W lighter than the slice minimum."""
        d = self.A.dec[s]
        sd = self.sd[s]
        S = synd.shape[0]
        W = np.zeros((S, 2))
        Z = np.zeros((S, 2))
        memo = {}
        for i in range(S):
            key = synd[i].tobytes()
            if key in memo:
                W[i], Z[i] = memo[key]
                self.stats['memo'][s] += 1
                continue
            e = self.bp[s].decode(synd[i])
            x0 = np.flatnonzero(e)
            w0 = float(d.w[x0].sum())
            c0 = int(d.L[x0].sum() % 2)
            if not d.check(synd[i], x0, c0):
                if skip_w is not None:
                    w, z = self._two_runs(sd, synd[i], None, self._seed(s, synd[i], None))
                    if min(w) > skip_w:
                        self.stats['skipped'][s] += 1
                        W[i] = w
                        Z[i] = z
                        continue
                w0, x0, c0 = d.best_any(synd[i])
                self.stats['ilp_fallback'][s] += 1
            x1 = self._seed(s, synd[i], c0)
            w, z = self._two_runs(sd, synd[i], x0, x1)
            if skip_w is not None and min(w) > skip_w:
                self.stats['skipped'][s] += 1
            elif w[c0] < w0 - 1e-6 or w[1 - c0] < w0 - 1e-6:
                # BP+OSD was not optimal: exact x0 by integer programming
                w0, x0, c0 = d.best_any(synd[i])
                x1 = self._seed(s, synd[i], c0)
                w, z = self._two_runs(sd, synd[i], x0, x1)
                self.stats['ilp_fallback'][s] += 1
            elif check > 0 and rng is not None and rng.random() < check:
                wi, xi, ci = d.best_any(synd[i])
                w2, z2 = sd.decode_one(synd[i], xi)
                self.stats['check_n'][s] += 1
                lp1 = np.min(z) - np.logaddexp(z[0], z[1])
                lp2 = np.min(z2) - np.logaddexp(z2[0], z2[1])
                self.stats['check_logpw'][s].append(lp1 - lp2)
                if abs(wi - w0) > 1e-6 or abs(lp1 - lp2) > 0.05:
                    self.stats['check_bad'][s] += 1
            W[i] = w
            Z[i] = z
            memo[key] = (w.copy(), z.copy())
        return W, Z

    def run(self, shots_file, check=0.02, seed=7, limit=None, masked=False, skip_w=None):
        A = self.A
        sh = A.load(shots_file)
        ok = sh['ok']
        if masked:
            # rows that pass every check except lambda (the masked population): decoded as if lambda had read 1
            ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
            ok = (sh['lam'] != 1) & sh['catok'] & ~(sh['D'][:, ps].any(axis=1))
        idx = np.flatnonzero(ok)
        if limit:
            idx = idx[:limit]
        rng = np.random.default_rng(seed)
        out = {}
        for s in 'XZ':
            synd = A.syndromes(s, sh['D'][idx])[:, A.dec[s].keep]
            t0 = time.time()
            W, Z = self.decode_sector(s, synd, check=check, rng=rng, skip_w=skip_w)
            out[s] = (W, Z)
            print('%s: %d shots in %.0fs; ILP fallbacks %d; checks %d (bad %d); heavy shots without ILP %d; '
                  'valid wrong-class seeds %d; repeated syndromes %d; seeds too large %d' % (
                      s, len(idx), time.time() - t0, self.stats['ilp_fallback'][s], self.stats['check_n'][s],
                      self.stats['check_bad'][s], self.stats['skipped'][s], self.stats['seed_ok'][s],
                      self.stats['memo'][s], self.stats.get('seed_skip', 0)), flush=True)
        res = {}
        for s in 'XZ':
            W, Z = out[s]
            zmax = np.maximum(Z[:, 0], Z[:, 1])
            zmin = np.minimum(Z[:, 0], Z[:, 1])
            pw = np.exp(zmin - zmax) / (1 + np.exp(zmin - zmax))
            pred = (Z[:, 1] > Z[:, 0]).astype(np.uint8)
            lo = np.minimum(W[:, 0], W[:, 1])
            hi = np.maximum(W[:, 0], W[:, 1])
            gap = np.where(hi >= 1e290, 999.0, (hi - lo) * 10 / math.log(10))
            res[s] = dict(W=W, Z=Z, pw=pw, pred=pred, gap=gap)
        a = (sh['fx'][idx][:, A.zbar_pos].sum(axis=1) % 2) ^ res['X']['pred']
        b = (sh['fz'][idx][:, A.xbar_pos].sum(axis=1) % 2) ^ res['Z']['pred']
        F = fidelity(sh['psi'][idx], a, b)
        return dict(idx=idx, gX=res['X']['gap'], gZ=res['Z']['gap'], pwX=res['X']['pw'], pwZ=res['Z']['pw'], F=F,
                    wX=res['X']['W'], wZ=res['Z']['W'], zX=res['X']['Z'], zZ=res['Z']['Z'],
                    n_rows=sh['rows'], n_ok=int(ok.sum()))


def main():
    pir, shots, n_total = sys.argv[1], sys.argv[2], int(sys.argv[3])
    lam_q = float(sys.argv[4]) if len(sys.argv) > 4 else 3.4e-6
    tag = sys.argv[5] if len(sys.argv) > 5 else 'bb1'
    check = float(sys.argv[6]) if len(sys.argv) > 6 else 0.02
    limit = int(sys.argv[7]) if len(sys.argv) > 7 and int(sys.argv[7]) > 0 else None
    masked = len(sys.argv) > 8 and sys.argv[8] == 'masked'
    skip_w = float(sys.argv[9]) if len(sys.argv) > 9 and sys.argv[9] != 'none' else None
    t0 = time.time()
    P = BBPass(pir, lam_q=lam_q)
    r = P.run(shots, check=check, limit=limit, masked=masked, skip_w=skip_w)
    if masked:
        F = r['F']
        print('masked population: %d rows; F=1 %d, Xbar %d, Zbar %d, sum(1-F) %.1f' % (
            len(F), (F > 1 - 1e-6).sum(), (np.abs(F - 0.25) < 1e-6).sum(), (F < 1e-6).sum(), (1 - F).sum()))
        np.savez(shots + '.' + tag + '.masked.npz', **{k: v for k, v in r.items() if isinstance(v, np.ndarray)},
                 n_ok=r['n_ok'], n_rows=r['n_rows'])
        return
    F = r['F']
    isX = np.abs(F - 0.25) < 1e-6
    isZ = F < 1e-6
    isY = np.abs(F - 0.75) < 1e-6
    print('shots %d, OK %d (%.4f of total); failures Xbar %d Zbar %d Ybar %d other %d (%.0fs)' % (
        n_total, r['n_ok'], r['n_ok'] / n_total, isX.sum(), isZ.sum(), isY.sum(),
        ((F < 1 - 1e-6) & ~isX & ~isZ & ~isY).sum(), time.time() - t0))
    est = 0.75 * r['pwX'] + r['pwZ']
    o = np.argsort(est, kind='stable')
    cum = np.cumsum(est[o]) / np.arange(1, len(o) + 1)
    scale = r['n_ok'] / len(r['idx'])
    print('posterior threshold frontier (pass only, no masking term): target | A_pass | n acc | obs X Z | est sum')
    for t in (1e-4, 1e-5, 1e-6, 1e-7, 1e-8, 3e-9, 1e-9):
        kk = np.flatnonzero(cum <= t)
        if len(kk) == 0:
            print('  %.0e | none' % t)
            continue
        n = kk[-1] + 1
        acc = o[:n]
        print('  %.0e | %.4f | %d | %d %d | %.3g' % (t, n * scale / n_total, n, isX[acc].sum(), isZ[acc].sum(),
                                                     (0.75 * r['pwX'][acc]).sum() + r['pwZ'][acc].sum()))
    for s in 'XZ':
        lp = np.array(P.stats['check_logpw'][s])
        if len(lp):
            print('check %s: n %d, |log pw ratio| max %.3g, n>0.05: %d' % (s, len(lp), np.abs(lp).max(),
                                                                          (np.abs(lp) > 0.05).sum()))
    np.savez(shots + '.' + tag + '.npz', **{k: v for k, v in r.items() if isinstance(v, np.ndarray)},
             n_ok=r['n_ok'], n_rows=r['n_rows'])


if __name__ == '__main__':
    main()
