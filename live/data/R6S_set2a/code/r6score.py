"""Round-6 re-score of the recovered shots of one s2qj chunk, decode only (agent R6S).

For the rows of <stem>.dec.npz idx_rec (the recovered shots of R3S's Steane posterior v4), read their detectors from
the chunk's jsonl(.gz), compute the catalyst posterior v6 (steanepost6.SteanePost6, cand='perq', w3=True, readout
rates mu from mufit.py, optional block channel) and write <stem>.r6.npz with
    idx_rec, est_cat_v4 (from dec.npz), est_cat_v6, est_cat_r6 = max(v4, v6)
The decode of the recovered shots is unchanged: a candidate arm's score becomes est - est_cat_v4 + est_cat_r6 (the
light-shot rule and the total cap est < 1e-2 as before), so the change can only reject shots.
    python r6score.py <pir> <shots.jsonl[.gz]> <dec.npz> <out.r6.npz> --mu <muc.json> [--blk <blkrates.json>]
"""
import gzip
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
for _p in ('/tmp/claude-0/decstudy/R4S_set2a/code', os.path.join(HERE, '..', '..', 'R4S_set2a', 'code'),
           os.path.join(HERE, '..', '..', 'R5F_fix', 'r4s_code')):
    if os.path.isdir(_p) and os.path.exists(os.path.join(_p, 'steanepost2.py')):
        sys.path.insert(1, _p)
        break
import r4env  # noqa: E402,F401
from steanepost6 import SteanePost6  # noqa: E402


def main():
    a = sys.argv[1:]
    pir, fj, fdec, out = a[0], a[1], a[2], a[3]
    fmu = a[a.index('--mu') + 1]
    blk = a[a.index('--blk') + 1] if '--blk' in a else None
    t0 = time.time()
    d = np.load(fdec)
    idx = d['idx_rec'].astype(np.int64)
    e4 = d['est_cat'].astype(float)
    M = SteanePost6(pir, cand='perq', w3=True, blk=blk)
    mu = json.load(open(fmu))
    M.set_mu({s: np.array(mu[s]) for s in 'XZ'})
    ids = sorted(set(int(x) for s in 'XZ' for _, v in M.SL.sl[s] for x in v))
    ndet = max(ids) + 1
    want = {int(r): k for k, r in enumerate(idx)}
    D = np.zeros((len(idx), ndet), np.uint8)
    seen = np.zeros(len(idx), bool)
    op = gzip.open if fj.endswith('.gz') else open
    n = 0
    with op(fj, 'rt') as fh:
        for l in fh:
            if '"fin"' not in l:
                continue
            k = want.get(n)
            if k is not None:
                i = l.index('"det":[') + 7
                j = l.index(']', i)
                dd = [int(x) for x in l[i:j].split(',') if x]
                D[k, [x for x in dd if x < ndet]] = 1
                seen[k] = True
            n += 1
    assert seen.all(), 'rows of dec.npz missing from the shot file'
    C = M.SL.codes(D)
    e6 = np.zeros(len(idx))
    cache = {}
    for k in range(len(idx)):
        key = (C['X'][k].tobytes(), C['Z'][k].tobytes())
        v = cache.get(key)
        if v is None:
            v = M.explain({'X': C['X'][k], 'Z': C['Z'][k]})[0]['est_cat']
            cache[key] = v
        e6[k] = v
    r6 = np.maximum(e4, e6)
    np.savez(out + '.tmp.npz', idx_rec=idx, est_cat_v4=e4, est_cat_v6=e6, est_cat_r6=r6, mu_file=os.path.basename(fmu),
             blk_file=os.path.basename(blk) if blk else '')
    os.replace(out + '.tmp.npz', out)
    print('%s: %d recovered shots, %d raised x10 or more, %d now >= 1e-2 (%.0fs)' % (
        os.path.basename(out), len(idx), int((r6 >= 10 * e4).sum()), int(((r6 >= 1e-2) & (e4 < 1e-2)).sum()),
        time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
