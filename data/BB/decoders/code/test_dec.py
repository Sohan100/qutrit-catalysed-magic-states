"""Smoke test: decode the first N shots of block 0 with several decoders, report failures and CPU time.

  python test_dec.py STEM N dec1 dec2 ...
Also checks single-mechanism syndromes on 300 random columns (every decoder should correct a single fault).
"""
import sys
sys.dont_write_bytecode = True
import os
import time
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import points  # noqa: E402
import decoders2  # noqa: E402

stem, N = sys.argv[1], int(sys.argv[2])
dem = points.DEM(stem)
dets, syn, obs = points.load_block(stem, 0, dem)
dets, syn, obs = dets[:N], syn[:N], obs[:N]
rng = np.random.default_rng(1)
cols = rng.choice(dem.H.shape[1], 300, replace=False)
for name in sys.argv[3:]:
    t0 = time.time()
    dec = decoders2.make(name, dem, stem)
    tset = time.time() - t0
    if name.startswith('gari'):
        print('  gari settings', dec.settings)
    fails = fails0 = 0
    cpu = []
    conv = 0
    for s in range(N):
        isfull = name.startswith('gari') or getattr(dec, 'full', False)
        if not (dets[s].any() if isfull else syn[s].any()):
            continue
        c0 = time.thread_time()
        o = dec.decode(syn[s], dets[s])
        cpu.append(time.thread_time() - c0)
        pred = o['obs'] if 'obs' in o else (dem.L.astype(int) @ o['err'].astype(int)) % 2
        if 'err' in o:
            chk = (dem.H @ o['err'].astype(np.int64)) % 2
            if not np.array_equal(chk.astype(np.uint8), syn[s]) and o['conv']:
                print('  WARNING: converged but syndrome mismatch at shot', s)
        w = pred != obs[s]
        fails += int(w.any())
        fails0 += int(w[0])
        conv += int(o['conv'])
    single_bad = 0
    if not (name.startswith('gari') or getattr(dec, 'full', False)):
        for j in cols:
            e = np.zeros(dem.H.shape[1], dtype=np.uint8)
            e[j] = 1
            sy = (dem.H @ e.astype(np.int64)) % 2
            o = dec.decode(sy.astype(np.uint8), None)
            pred = o['obs'] if 'obs' in o else (dem.L.astype(int) @ o['err'].astype(int)) % 2
            single_bad += int(np.any(pred != dem.L[:, j]))
    cpu = np.array(cpu)
    print('%-10s setup=%.1fs called=%d fails=%d fail0=%d conv=%d mean_cpu=%.2fms p99=%.1fms max=%.1fms single_bad=%d'
          % (name, tset, len(cpu), fails, fails0, conv, 1e3 * cpu.mean(), 1e3 * np.percentile(cpu, 99),
             1e3 * cpu.max(), single_bad), flush=True)
