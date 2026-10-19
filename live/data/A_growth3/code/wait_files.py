"""Wait until the glob pattern matches at least N files whose .cand.log has a final JSON line, or T minutes pass."""
import glob, sys, time, os
pat, n, tmax = sys.argv[1], int(sys.argv[2]), float(sys.argv[3])
t0 = time.time()
while time.time() - t0 < 60 * tmax:
    ok = 0
    for f in glob.glob(pat):
        lg = f.replace('.cand.npz', '.cand.log')
        try:
            if os.path.exists(lg) and '"tag"' in open(lg).read():
                ok += 1
        except Exception:
            pass
    if ok >= n:
        break
    time.sleep(20)
print('ready', ok, 'after %.0fs' % (time.time() - t0))
