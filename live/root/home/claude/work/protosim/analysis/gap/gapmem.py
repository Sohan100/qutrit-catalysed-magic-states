"""Complementary-gap post-selection on a rotated surface-code memory (stim + pymatching), main session.
The observable's mechanisms must be boundary edges; each is rerouted to a virtual detector L, and the two logical
classes are the min-weight solutions with L=0 and L=1.  python3 gapmem.py d rounds p shots"""
import sys, math, numpy as np, stim, pymatching

def build(d, rounds, p, basis='z'):
    c = stim.Circuit.generated('surface_code:rotated_memory_%s' % basis, distance=d, rounds=rounds,
                               after_clifford_depolarization=p, before_round_data_depolarization=p,
                               before_measure_flip_probability=p, after_reset_flip_probability=p)
    return c

def dem_with_L(c):
    dem = c.detector_error_model(decompose_errors=True)
    nd = dem.num_detectors
    L = nd
    out = stim.DetectorErrorModel()
    bad = 0
    for inst in dem.flattened():
        if inst.type != 'error':
            out.append(inst); continue
        p = inst.args_copy()[0]
        # split decomposed components by '^' separators
        comps, cur = [], []
        for t in inst.targets_copy():
            if t.is_separator():
                comps.append(cur); cur = []
            else:
                cur.append(t)
        comps.append(cur)
        newcomps = []
        for comp in comps:
            dets = [t.val for t in comp if t.is_relative_detector_id()]
            obs = [t.val for t in comp if t.is_logical_observable_id()]
            if obs:
                if len(dets) != 1:
                    bad += 1
                dets = dets + [L]
            newcomps.append(dets)
        tg = []
        for i, dets in enumerate(newcomps):
            if i:
                tg.append(stim.target_separator())
            tg += [stim.target_relative_detector_id(x) for x in dets]
        out.append(stim.DemInstruction('error', [p], tg))
    out.append(stim.DemInstruction('detector', [], [stim.target_relative_detector_id(L)]))
    return out, nd, bad

if __name__ == '__main__':
    d, rounds, p, shots = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), int(sys.argv[4])
    c = build(d, rounds, p)
    demL, nd, bad = dem_with_L(c)
    m = pymatching.Matching.from_detector_error_model(demL)
    sampler = c.compile_detector_sampler()
    det, obs = sampler.sample(shots, separate_observables=True)
    obs = obs[:, 0].astype(np.uint8)
    S = np.zeros((shots, nd + 1), dtype=np.uint8)
    S[:, :nd] = det
    _, w0 = m.decode_batch(S, return_weights=True)
    S[:, nd] = 1
    _, w1 = m.decode_batch(S, return_weights=True)
    pred = (w1 < w0).astype(np.uint8)
    gap = np.abs(w1 - w0)          # natural-log weight units
    gap_db = gap * 10 / math.log(10)
    err = pred ^ obs
    print('d', d, 'rounds', rounds, 'p', p, 'shots', shots, 'nonbdry_obs_edges', bad, 'P_L', err.mean())
    for cut in [0, 10, 20, 30, 40, 50, 60, 70, 80, 90, 100]:
        acc = gap_db >= cut
        ne = int(err[acc].sum())
        print('  cut %3d dB  acc %.4f  errors %d  P_L|acc %.3g' % (cut, acc.mean(), ne, ne / max(acc.sum(), 1)))

def calib(gap_db, err, bins=(0, 5, 10, 15, 20, 25, 30, 35, 40, 50, 60)):
    out = []
    for lo, hi in zip(bins[:-1], bins[1:]):
        sel = (gap_db >= lo) & (gap_db < hi)
        n = int(sel.sum())
        if n == 0:
            continue
        obs = err[sel].mean()
        pred = np.mean(1 / (1 + 10 ** (gap_db[sel] / 10)))
        out.append((lo, hi, n, int(err[sel].sum()), obs, pred))
    return out
