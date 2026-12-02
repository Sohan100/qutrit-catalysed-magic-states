"""Checks: schedule validity, noiseless determinism, DEM sizes, noise census, decode timing."""
import sys; sys.dont_write_bytecode = True
import os, time, numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import noise as N, run_mem as R, decoders
ns = [int(a) for a in sys.argv[1:]] or [72, 144, 90]
for n in ns:
    d = R.PAPER_D[n]
    st, tags, info = N.compile_circuit(n, d, 'NONE', 0.0)
    dets, obs = st.compile_detector_sampler().sample(200, separate_observables=True)
    print(n, 'noiseless: det fires', int(dets.sum()), 'obs flips', int(obs.sum()), 'ndet', st.num_detectors,
          'nobs', st.num_observables, 'nqubits', st.num_qubits, 'ticks', st.num_ticks, flush=True)
    for model in ('SD6', 'SI1000'):
        t0 = time.time()
        pt = R.Point(n, model, 1e-3, d, save_circuit=False)
        nz, gz = N.census(pt.full)
        print(' ', model, 'setup %.1fs' % (time.time() - t0), 'H', pt.H.shape, 'nnz', pt.H.nnz,
              'ticks', pt.full.num_ticks, flush=True)
        print('    noise', sorted((k[0], k[1], v) for k, v in nz.items()))
        print('    gates', dict(gz))
        dets, obs = pt.sample(400)
        syn = dets[:, pt.zsel].astype(np.uint8)
        print('    mean Z det events/shot %.1f, P(any det in cycle 2) all %.3f z %.3f' % (
            syn.sum(1).mean(), dets[:, pt.cyc_all[2]].any(1).mean(), dets[:, pt.cyc_z[2]].any(1).mean()))
        for spec in ['bposd:osd_order=0,max_iter=1000', 'bposd:osd_order=7,max_iter=1000',
                     'bposd:osd_order=7,max_iter=1000,ms_scaling_factor=1.0',
                     'bplsd:lsd_order=0,max_iter=1000']:
            k = 100 if n == 72 else 60
            pred, soft, dt = decoders.run(spec, pt.H, pt.priors, syn[:k])
            po = ((pt.L @ pred.T).T % 2).astype(np.uint8)
            ok = (((pt.H @ pred.T).T % 2).astype(np.uint8) == syn[:k]).all()
            print('    %-55s %.2f ms/shot  conv %.2f  syndrome-ok %s  fails %d' % (
                spec, 1000 * dt / k, soft['converged'].mean(), ok, int((po != obs[:k]).any(1).sum())), flush=True)
