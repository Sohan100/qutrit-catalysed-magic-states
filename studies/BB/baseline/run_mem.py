"""BB memory runs: sample protosim-compiled stim circuits, decode the Z-sector DEM with plug-in decoders.

Usage (one point, one or more decoders decoding the same shots):
  python run_mem.py --code 72 --noise SD6 --p 1e-3 [--rounds 6] --dec 'bposd:osd_order=7' [--dec ...]
                    [--max-errors 100] [--max-shots 1e6] [--max-seconds 3600] [--batch 2000] [--tag grid]
Appends one JSON line per decoder to results.jsonl (make_csv.py turns it into results.csv).

Decoding matrix: stim detector_error_model(decompose_errors=False) of the same circuit without the X detectors
(memory-basis checks only), one column per DEM error, priors = DEM probabilities, L = observable matrix.  A shot fails if
L e_hat != observed flips for ANY of the k observables.  Shots with no Z detection event are predicted trivially
(no decoder call; every decoder would return 0 there).
"""
import sys
sys.dont_write_bytecode = True
import argparse
import json
import os
import time
import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import noise as N  # noqa: E402
import bbcircuit  # noqa: E402
import decoders  # noqa: E402

PAPER_D = {72: 6, 90: 10, 144: 12}


def dem_matrices(dem):
    """(H csc n_det x n_err, priors, L csr k x n_err) from a DEM without separators."""
    rows, cols, lrows, lcols, pri = [], [], [], [], []
    j = 0
    for inst in dem.flattened():
        if inst.type != 'error':
            continue
        p = inst.args_copy()[0]
        dets, obs = [], []
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets.append(t.val)
            elif t.is_logical_observable_id():
                obs.append(t.val)
            elif t.is_separator():
                raise ValueError('separator in DEM')
        if not dets:
            if obs:
                raise ValueError('undetectable logical error in DEM')
            continue
        rows += dets
        cols += [j] * len(dets)
        lrows += obs
        lcols += [j] * len(obs)
        pri.append(p)
        j += 1
    H = sp.csc_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)), shape=(dem.num_detectors, j))
    L = sp.csr_matrix((np.ones(len(lrows), dtype=np.uint8), (lrows, lcols)), shape=(dem.num_observables, j))
    return H, np.array(pri), L


class Point:
    """Circuits, DEM and detector bookkeeping for one (code, noise, p, rounds)."""

    def __init__(self, n, model, p, rounds, save_circuit=True, basis='Z'):
        self.n, self.model, self.p, self.rounds, self.basis = n, model, p, rounds, basis
        self.full, tags, self.info = N.compile_circuit(n, rounds, model, p, x_dets=True, basis=basis)
        zc, ztags, _ = N.compile_circuit(n, rounds, model, p, x_dets=False, basis=basis)
        self.typ, self.rnd, self.chk = bbcircuit.parse_tags(tags)
        mtyp = 0 if basis == 'Z' else 1          # 'main' detectors = memory basis (named z* below for Z memory)
        zsel = np.flatnonzero(self.typ == mtyp)
        assert [tuple(tags[i]) for i in zsel] == [tuple(t) for t in ztags], 'Z detector order mismatch'
        self.zsel = zsel
        self.dem = zc.detector_error_model(decompose_errors=False)
        self.H, self.priors, self.L = dem_matrices(self.dem)
        self.Lt = self.L.T.tocsr()
        self.sampler = self.full.compile_detector_sampler()
        if save_circuit:
            d = os.path.join(HERE, 'circuits')
            os.makedirs(d, exist_ok=True)
            stem = 'bb%d_r%d_%s_%s_%g' % (n, rounds, basis, model, p)
            self.full.to_file(os.path.join(d, stem + '.stim'))
        # detection-statistics bookkeeping: per cycle r = 0..rounds-1 (Z dets of cycle r, X dets of cycle r>0)
        self.cyc_all = [np.flatnonzero(self.rnd == r) for r in range(rounds)]
        self.cyc_z = [np.flatnonzero((self.rnd == r) & (self.typ == mtyp)) for r in range(rounds)]

    def sample(self, shots, seed=None):
        dets, obs = self.sampler.sample(shots, separate_observables=True, bit_packed=False)
        return dets, obs


def run_point(n, model, p, rounds, specs, max_errors=100, max_shots=10**6, max_seconds=3600, batch=2000,
              seed=None, tag='', out=None, log=print, basis='Z'):
    t_setup = time.time()
    pt = Point(n, model, p, rounds, basis=basis)
    t_setup = time.time() - t_setup
    nd = len(specs)
    errs = np.zeros(nd, dtype=np.int64)
    errs_obs = np.zeros((nd, pt.L.shape[0]), dtype=np.int64)
    dtime = np.zeros(nd)
    nconv = np.zeros(nd, dtype=np.int64)
    ncalled = 0
    shots = 0
    any_cyc_all = np.zeros(rounds, dtype=np.int64)
    any_cyc_z = np.zeros(rounds, dtype=np.int64)
    silent_all = silent_z = 0
    ndet_events = 0
    t0 = time.time()
    while True:
        b = int(min(batch, max_shots - shots))
        if b <= 0:
            break
        dets, obs = pt.sample(b)
        dets = dets.astype(np.uint8)
        for r in range(rounds):
            any_cyc_all[r] += int(dets[:, pt.cyc_all[r]].any(axis=1).sum())
            any_cyc_z[r] += int(dets[:, pt.cyc_z[r]].any(axis=1).sum())
        silent_all += int((~dets.any(axis=1)).sum())
        syn = dets[:, pt.zsel]
        nz = syn.any(axis=1)
        silent_z += int((~nz).sum())
        ndet_events += int(syn.sum())
        idx = np.flatnonzero(nz)
        ncalled += len(idx)
        obs = obs.astype(np.uint8)
        for i, spec in enumerate(specs):
            pred_obs = np.zeros_like(obs)
            if len(idx):
                pred, soft, dt = decoders.run(spec, pt.H, pt.priors, syn[idx])
                dtime[i] += dt
                if isinstance(pred, dict):
                    pred_obs[idx] = pred['obs']
                else:
                    pred_obs[idx] = ((pt.L @ pred.T).T % 2).astype(np.uint8)   # uint8 wrap keeps parity
                if soft is not None and 'converged' in soft:
                    nconv[i] += int(np.sum(soft['converged']))
            wrong = (pred_obs != obs)
            errs[i] += int(wrong.any(axis=1).sum())
            errs_obs[i] += wrong.sum(axis=0)
        shots += b
        el = time.time() - t0
        log('  %s %d %s p=%g r=%d shots=%d errs=%s  %.0fs' % (tag, n, model, p, rounds, shots, errs.tolist(), el))
        if errs.min() >= max_errors or shots >= max_shots or el >= max_seconds:
            break
    el = time.time() - t0
    recs = []
    for i, spec in enumerate(specs):
        rec = dict(tag=tag, code=n, d=PAPER_D[n], noise=model, p=p, rounds=rounds, basis=basis, decoder=spec,
                   shots=shots,
                   errors=int(errs[i]), errors_obs=errs_obs[i].tolist(), obs0_errors=int(errs_obs[i][0]),
                   decoder_calls=ncalled, decode_seconds=float(dtime[i]), bp_converged=int(nconv[i]),
                   any_det_cycle_all=any_cyc_all.tolist(), any_det_cycle_z=any_cyc_z.tolist(),
                   silent_all=silent_all, silent_z=silent_z, z_det_events=ndet_events,
                   n_det_z=int(pt.H.shape[0]), n_err=int(pt.H.shape[1]), wall_seconds=el, setup_seconds=t_setup,
                   time=time.strftime('%Y-%m-%d %H:%M:%S'))
        recs.append(rec)
        if out:
            with open(out, 'a') as f:
                f.write(json.dumps(rec) + '\n')
    return recs


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('--code', type=int, required=True)
    ap.add_argument('--noise', default='SD6')
    ap.add_argument('--p', type=float, nargs='+', required=True)
    ap.add_argument('--rounds', type=int, default=None)
    ap.add_argument('--dec', action='append', default=None)
    ap.add_argument('--max-errors', type=int, default=100)
    ap.add_argument('--max-shots', type=float, default=1e6)
    ap.add_argument('--max-seconds', type=float, default=3600)
    ap.add_argument('--batch', type=int, default=2000)
    ap.add_argument('--tag', default='')
    ap.add_argument('--basis', default='Z')
    ap.add_argument('--out', default=os.path.join(HERE, 'results.jsonl'))
    a = ap.parse_args()
    rounds = a.rounds or PAPER_D[a.code]
    specs = a.dec or ['bposd:osd_order=7']
    for p in a.p:
        run_point(a.code, a.noise, p, rounds, specs, a.max_errors, int(a.max_shots), a.max_seconds, a.batch,
                  tag=a.tag, out=a.out, log=lambda s: print(s, flush=True), basis=a.basis)


if __name__ == '__main__':
    main()
