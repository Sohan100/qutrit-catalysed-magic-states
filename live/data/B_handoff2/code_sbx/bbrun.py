"""Production set-2 pass decode (post/bbpass.py main, unchanged arguments) with a lock around the table build, so that
parallel jobs of one point do not read half-written tables (agent B_handoff2).
    python bbrun.py <pir> <shots.jsonl> <n_total> <lam_q> <tag> <check> <limit> <ok|masked> <skip_w>"""
import os, sys, time
pir = sys.argv[1]
PROTOSIM = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(pir))))
sys.path.insert(0, PROTOSIM)
import numpy as np
import post.bbpass as bp


def main():
    pir, shots, n_total = sys.argv[1], sys.argv[2], int(sys.argv[3])
    lam_q = float(sys.argv[4]); tag = sys.argv[5]; check = float(sys.argv[6])
    limit = int(sys.argv[7]) if int(sys.argv[7]) > 0 else None
    masked = sys.argv[8] == 'masked'
    skip_w = float(sys.argv[9]) if sys.argv[9] != 'none' else None
    tdir = os.environ.get('BB_TABLES') or os.path.join(os.path.dirname(os.path.abspath(shots)), 'tables')
    os.makedirs(tdir, exist_ok=True)
    lock = os.path.join(tdir, 'lock_' + os.path.basename(pir)[:-4] + '_%g' % lam_q)
    t0 = time.time()
    while True:
        try:
            fd = os.open(lock, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
            os.close(fd)
            break
        except FileExistsError:
            try:
                if time.time() - os.path.getmtime(lock) > 1800:
                    os.remove(lock)
            except OSError:
                pass
            time.sleep(3)
    try:
        P = bp.BBPass(pir, lam_q=lam_q, table_dir=tdir, verbose=False)
    finally:
        os.remove(lock)
    print('BBPass ready in %.0fs' % (time.time() - t0), flush=True)
    r = P.run(shots, check=check, limit=limit, masked=masked, skip_w=skip_w)
    F = r['F']
    isX = np.abs(F - 0.25) < 1e-6; isZ = F < 1e-6
    print('shots %d, OK %d; failures Xbar %d Zbar %d (%.0fs)' % (n_total, r['n_ok'], isX.sum(), isZ.sum(),
                                                               time.time() - t0), flush=True)
    np.savez(shots + '.' + tag + '.npz', **{k: v for k, v in r.items() if isinstance(v, np.ndarray)},
             n_ok=r['n_ok'], n_rows=r['n_rows'])


if __name__ == '__main__':
    main()
