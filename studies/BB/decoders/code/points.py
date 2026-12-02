"""Benchmark points: circuits, DEMs and shot files for the decoder study.

A point is (code n, noise model, p, basis).  We reuse the baseline circuit builder and noise compiler in
studies/BB/baseline (bbcircuit.py, noise.py, run_mem.Point) without modifying them.  For each point we write

  circuits/<stem>.full.stim     the noisy memory circuit with both detector types (X detectors for r > 0)
  dem/<stem>.npz                the memory-basis DEM as matrices: H (n_det x n_err), priors, L (k x n_err),
                                zsel (positions of the memory-basis detectors among the full detectors),
                                and the full detector type array typ (0 = Z, 1 = X)
  dem/<stem>.Z.dem              the memory-basis stim DEM (decompose_errors=False), used by Tesseract

Shots are sampled from the full circuit with a seed fixed by (stem, block) and saved in shots/<stem>/b<i>.npz
as bit-packed full detector records and observable flips.  Every decoder reads the same files.
"""
import sys
sys.dont_write_bytecode = True
import hashlib
import json
import os
import numpy as np
import scipy.sparse as sp

D = os.environ.get('BBDEC_DIR', '@QCAT_ROOT@/studies/BB/decoders')
BASELINE = '@QCAT_ROOT@/studies/BB/baseline'
PAPER_D = {72: 6, 90: 10, 144: 12}


def stem_of(n, model, p, basis='Z', rounds=None):
    rounds = rounds or PAPER_D[n]
    return 'bb%d_r%d_%s_%s_%g' % (n, rounds, basis, model, p)


def parse_stem(stem):
    a = stem.split('_')
    return dict(n=int(a[0][2:]), rounds=int(a[1][1:]), basis=a[2], model=a[3], p=float(a[4]))


def build(stem):
    """Compile circuits and DEM matrices for one point (needs protosim; run once per point)."""
    if BASELINE not in sys.path:
        sys.path.insert(0, BASELINE)
    import noise as baseline_noise  # noqa: E402
    baseline_noise.PIRDIR = os.path.join(D, 'tmp_pir')   # keep protosim's scratch files in our folder
    import run_mem  # noqa: E402  (baseline harness; read-only reuse)
    q = parse_stem(stem)
    os.makedirs(os.path.join(D, 'circuits'), exist_ok=True)
    os.makedirs(os.path.join(D, 'dem'), exist_ok=True)
    pt = run_mem.Point(q['n'], q['model'], q['p'], q['rounds'], save_circuit=False, basis=q['basis'])
    pt.full.to_file(os.path.join(D, 'circuits', stem + '.full.stim'))
    with open(os.path.join(D, 'dem', stem + '.Z.dem'), 'w') as f:
        f.write(str(pt.dem))
    H = pt.H.tocsc()
    np.savez_compressed(os.path.join(D, 'dem', stem + '.npz'),
                        H_indices=H.indices, H_indptr=H.indptr, H_shape=np.array(H.shape),
                        priors=pt.priors, L=pt.L.toarray().astype(np.uint8), zsel=pt.zsel,
                        typ=pt.typ, rnd=pt.rnd, chk=pt.chk)
    full_dem = pt.full.detector_error_model(decompose_errors=False)
    with open(os.path.join(D, 'dem', stem + '.full.dem'), 'w') as f:
        f.write(str(full_dem))
    info = dict(stem=stem, n_det_full=pt.full.num_detectors, n_det=H.shape[0], n_err=H.shape[1],
                k=int(pt.L.shape[0]), sum_p=float(pt.priors.sum()))
    with open(os.path.join(D, 'dem', stem + '.json'), 'w') as f:
        json.dump(info, f)
    return info


class DEM:
    """Memory-basis DEM matrices loaded from dem/<stem>.npz."""

    def __init__(self, stem):
        z = np.load(os.path.join(D, 'dem', stem + '.npz'))
        shape = tuple(z['H_shape'])
        self.H = sp.csc_matrix((np.ones(len(z['H_indices']), dtype=np.uint8), z['H_indices'], z['H_indptr']),
                               shape=shape)
        self.priors = z['priors'].astype(np.float64)
        self.L = z['L'].astype(np.uint8)
        self.zsel = z['zsel']
        self.typ = z['typ']
        self.rnd = z['rnd']
        self.chk = z['chk']
        self.stem = stem
        self.llr = np.log((1 - self.priors) / self.priors)
        self.k = self.L.shape[0]
        self.Lsp = sp.csr_matrix(self.L)

    def obs_of(self, err):
        """err: (shots, n_err) uint8 or bool -> (shots, k) uint8 observable flips."""
        e = sp.csr_matrix(err.astype(np.uint8))
        return (np.asarray((e @ self.Lsp.T).todense()) % 2).astype(np.uint8)

    def weight(self, err):
        return err.astype(np.float64) @ self.llr


def seed_of(stem, block):
    h = int(hashlib.sha256(stem.encode()).hexdigest()[:8], 16)
    return (h * 1000003 + block) % (2 ** 63)


def shot_path(stem, block):
    return os.path.join(D, 'shots', stem, 'b%04d.npz' % block)


def gen_block(stem, block, shots, circuit=None):
    import stim
    path = shot_path(stem, block)
    if os.path.exists(path):
        return path
    if circuit is None:
        circuit = stim.Circuit.from_file(os.path.join(D, 'circuits', stem + '.full.stim'))
    s = circuit.compile_detector_sampler(seed=seed_of(stem, block))
    dets, obs = s.sample(shots, separate_observables=True, bit_packed=True)
    os.makedirs(os.path.dirname(path), exist_ok=True)
    tmp = path + '.tmp%d.npz' % os.getpid()
    np.savez(tmp, dets=dets, obs=obs, n_det=circuit.num_detectors, n_obs=circuit.num_observables,
             shots=shots, seed=seed_of(stem, block))
    os.replace(tmp, path)
    return path


def load_block(stem, block, dem=None):
    """Returns (full detector bits (shots, n_det_full) uint8, Z syndrome (shots, n_det) uint8, obs (shots, k))."""
    z = np.load(shot_path(stem, block))
    nd, no, shots = int(z['n_det']), int(z['n_obs']), int(z['shots'])
    dets = np.unpackbits(z['dets'], axis=1, count=nd, bitorder='little')
    obs = np.unpackbits(z['obs'], axis=1, count=no, bitorder='little')
    if dem is None:
        dem = DEM(stem)
    syn = dets[:, dem.zsel]
    return dets, syn, obs


if __name__ == '__main__':
    cmd = sys.argv[1]
    if cmd == 'build':
        for st in sys.argv[2:]:
            if os.path.exists(os.path.join(D, 'dem', st + '.json')):
                print('exists', st)
                continue
            print(build(st), flush=True)
    elif cmd == 'gen':
        # gen <stem> <first_block> <n_blocks> <shots_per_block>
        import stim
        st, b0, nb, sh = sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
        c = stim.Circuit.from_file(os.path.join(D, 'circuits', st + '.full.stim'))
        for b in range(b0, b0 + nb):
            gen_block(st, b, sh, c)
        print('generated', st, b0, nb, sh, flush=True)
