"""Re-decoding of set-2 pass shots whose final outer round changes in the hand-off (agent G12).

The production decoder post/bbpass.py (BBPass: slice decoder with the BP+OSD seed and the integer-programming
fallback, light-shot skip at 30 nats as in runjob.sh) is run per sector on the pass detector vector of the shot with
the FINAL detectors of that sector replaced by the hand-off's first measurement of the source checks (Z checks: R_0,
X checks: recomputed from the final MX readout), both relative to the pass's last noisy round.
"""
import os, sys, time
import numpy as np
PROTOSIM = (os.environ.get('PROTOSIM') or ('@QCAT_ROOT@/root/home/claude/work/protosim' if os.path.isdir('@QCAT_ROOT@/root/home/claude/work/protosim') else os.getcwd()))
if PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)

Q_OF_P = {1e-5: 2.5e-8, 3e-5: 7.5e-8, 1e-4: 2.5e-7, 3e-4: 7.5e-7, 5e-4: 1.25e-6, 1e-3: 5e-6, 2e-3: 2e-5}
TABLES = os.environ.get('B_TABLES', '@QCAT_ROOT@/data/B_handoff2/tables')


def q_for(p):
    for k, v in Q_OF_P.items():
        if abs(k - p) < 1e-12 * max(1, k):
            return v
    raise KeyError(p)


class ReDecoder:
    def __init__(self, pir_pass, p):
        from post.bbpass import BBPass
        q = q_for(p)
        tdir = TABLES
        # reuse the production cache when it holds this design and q
        prod = os.environ.get('B_PROD_TABLES', '@QCAT_ROOT@/root/tmp/claude-0/scratch/s2/tables')
        stem = os.path.basename(pir_pass)[:-4]
        self.tmp = None
        if os.path.exists(os.path.join(prod, '%s_q%g_X.r0.npz' % (stem, q))):
            tdir = prod
        elif not os.path.exists(os.path.join(TABLES, '%s_q%g_X.r0.npz' % (stem, q))) and os.environ.get('HANDOFF_KEEP_TABLES') != '1':
            # tables are about 0.5 GB per design and point: build them in a private folder removed at exit
            import tempfile, atexit, shutil
            self.tmp = tdir = tempfile.mkdtemp(prefix='tables.', dir=TABLES if os.path.isdir(TABLES) else None)
            atexit.register(shutil.rmtree, self.tmp, True)
        os.makedirs(tdir, exist_ok=True)
        t0 = time.time()
        self.P = BBPass(pir_pass, lam_q=q, verbose=False, table_dir=tdir)
        self.init_s = time.time() - t0
        self.A = self.P.A

    def decode(self, dets, sector, fin_ids, new_fin):
        """dets: list of fired pass detector id lists; sector 'X' (final Z-check round) or 'Z' (final X-check round);
        fin_ids: FINAL detector ids of that sector's checks (check order); new_fin: (S, nchecks) values.
        Returns W (S, 2) class weights, Z (S, 2) class log sums."""
        A = self.A
        S = len(dets)
        D = np.zeros((S, A.ndet), dtype=np.uint8)
        for i, dl in enumerate(dets):
            D[i, list(dl)] = 1
        D[:, fin_ids] = new_fin
        synd = A.syndromes(sector, D)[:, A.dec[sector].keep]
        W, Z = self.P.decode_sector(sector, synd, check=0.0, rng=None, skip_w=30.0)
        return W, Z


def summarize(W, Z):
    zmax = np.maximum(Z[:, 0], Z[:, 1]); zmin = np.minimum(Z[:, 0], Z[:, 1])
    pw = np.exp(zmin - zmax) / (1 + np.exp(zmin - zmax))
    pred = (Z[:, 1] > Z[:, 0]).astype(np.uint8)
    return pred, pw
