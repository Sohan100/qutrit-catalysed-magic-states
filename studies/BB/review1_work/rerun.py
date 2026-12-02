"""Reviewer re-run: fresh shots (new seeds) at benchmark points, GARI-NMS-8 and Relay-BP-5 exactly as configured in
studies/BB/decoders/code (read-only import), one core.  Outputs go to studies/BB/review1_work only."""
import sys, os, time, json
sys.dont_write_bytecode = True
CODE = '@QCAT_ROOT@/studies/BB/decoders/code'
W = '@QCAT_ROOT@/studies/BB/review1_work'
D = '@QCAT_ROOT@/studies/BB/decoders'
sys.path.insert(0, CODE)
import numpy as np
import stim
import points
import decoders2
import gari_adapter

PLAN = [('bb72_r6_Z_SD6_0.002', 20261025, 4, 10000),
        ('bb72_r6_Z_SI1000_0.002', 20261026, 1, 10000),
        ('bb72_r6_Z_SD6_0.001', 20261027, 10, 10000)]

def run(stem, seed, nchunks, chunk):
    dem = points.DEM(stem)
    relay = decoders2.RelayDec(dem, 72, stop_nconv=5)
    gari = gari_adapter.GariDec(stem, 'gari8')
    print(stem, 'relay', json.dumps(relay.settings), 'gari', json.dumps(gari.settings), flush=True)
    circ = stim.Circuit.from_file(os.path.join(D, 'circuits', stem + '.full.stim'))
    sampler = circ.compile_detector_sampler(seed=seed)
    tot = dict(shots=0, fr=0, fg=0, only_r=0, only_g=0, fr0=0, fg0=0, cpu_r=0.0, cpu_g=0.0)
    for c in range(nchunks):
        out = os.path.join(W, '%s_s%d_c%02d.npz' % (stem, seed, c))
        if os.path.exists(out):
            z = np.load(out)
        else:
            dets, obs = sampler.sample(chunk, separate_observables=True)
            dets = dets.astype(np.uint8); obs = obs.astype(np.uint8)
            syn = dets[:, dem.zsel]
            pr = np.zeros_like(obs); pg = np.zeros_like(obs)
            cr = np.zeros(chunk); cg = np.zeros(chunk); itr = np.zeros(chunk, dtype=np.int32); itg = np.zeros(chunk, dtype=np.int32)
            for s in range(chunk):
                if syn[s].any():
                    t0 = time.thread_time()
                    o = relay.decode(syn[s])
                    cr[s] = time.thread_time() - t0
                    pr[s] = (dem.L.astype(np.int64) @ o['err'].astype(np.int64)) % 2
                    itr[s] = o['iters']
                if dets[s].any():
                    t0 = time.thread_time()
                    o = gari.decode(syn[s], dets[s])
                    cg[s] = time.thread_time() - t0
                    pg[s] = o['obs']
                    itg[s] = o['iters']
            np.savez_compressed(out, fail_r=(pr != obs).any(1), fail_g=(pg != obs).any(1), fail_r0=pr[:, 0] != obs[:, 0],
                                fail_g0=pg[:, 0] != obs[:, 0], cpu_r=cr, cpu_g=cg, it_r=itr, it_g=itg)
            z = np.load(out)
        a, b = z['fail_g'], z['fail_r']
        tot['shots'] += len(a); tot['fg'] += int(a.sum()); tot['fr'] += int(b.sum())
        tot['only_g'] += int((a & ~b).sum()); tot['only_r'] += int((b & ~a).sum())
        tot['fg0'] += int(z['fail_g0'].sum()); tot['fr0'] += int(z['fail_r0'].sum())
        tot['cpu_r'] += float(z['cpu_r'].sum()); tot['cpu_g'] += float(z['cpu_g'].sum())
        print(time.strftime('%T'), stem, 'chunk', c, json.dumps(tot), 'proc_cpu', round(time.process_time(), 1),
              flush=True)
    tot['ms_r'] = 1e3 * tot['cpu_r'] / tot['shots']; tot['ms_g'] = 1e3 * tot['cpu_g'] / tot['shots']
    print('RESULT', stem, seed, json.dumps(tot), flush=True)

if __name__ == '__main__':
    t0 = time.time()
    for stem, seed, n, ch in PLAN:
        run(stem, seed, n, ch)
    print('DONE wall', round(time.time() - t0), 'proc_cpu', round(time.process_time()), flush=True)
