"""Re-score the recovered shots of s2qj chunks with the round-6 posterior variants pwm and pwmb (agent R6S): pw
(wider pair search + weight-3 readout events) with the unbiased readout rates of mufit.py (pwm), plus the
block-injection channel of blkrates.py (pwmb).  Copy of rescore6.py.
Input: <stem>.rec.npz from xrec.py (detector lists of the rows in dec.npz idx_rec, same order).  Output:
<out_dir>/<stem>.r7.npz with est_cat (= p_fatal / 2) and pf_X, pf_Z per variant, aligned with idx_rec.
Variants: v4 (steanepost2 as in production), perq (wider pair search), w3 (weight-3 readout events), pw (both).
The posterior depends on the slot codes only, so identical codes share one evaluation.
    python3 rescore6.py <out_dir> <rec.npz> [<rec.npz> ...]"""
import json
import os
import re
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, '@QCAT_ROOT@/data/R4S_set2a/code')
import r4env  # noqa: E402,F401
from steanepost6 import SteanePost6  # noqa: E402

PIRD = '@QCAT_ROOT@/root/home/claude/work/protosim/runs/pir'
TUNE = '@QCAT_ROOT@/data/R4S_set2a/code/tune'
VARIANTS = (('pwm', 'perq', True, False), ('pwmb', 'perq', True, True))
_models = {}


def models(noise, p):
    key = (noise, p)
    if key not in _models:
        pir = '%s/s2qj_%s_%s.pir' % (PIRD, noise, p)
        R6 = os.path.dirname(HERE)
        mu = json.load(open('%s/tune/muc_%s_%s.json' % (R6, noise, p)))
        blk = '%s/census/blkrates_%s_%s.json' % (R6, noise, p)
        ms = {}
        for name, cand, w3, b in VARIANTS:
            M = SteanePost6(pir, cand=cand, w3=w3, blk=(blk if b else None))
            M.set_mu({s: np.array(mu[s]) for s in 'XZ'})
            ms[name] = M
        _models[key] = ms
    return _models[key]


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    for f in sys.argv[2:]:
        base = os.path.basename(f)[:-len('.rec.npz')]
        o = os.path.join(out, base + '.r7.npz')
        if os.path.exists(o):
            continue
        m = re.match(r's2qj\.(\w+)\.([0-9.e-]+)\.s(\d+)$', base)
        noise, p = m.group(1), m.group(2)
        ms = models(noise, p)
        z = np.load(f)
        idx, ptr, det = z['idx_rec'], z['ptr'], z['det']
        n = len(idx)
        M0 = ms['pwm']
        ndet = int(det.max()) + 1 if len(det) else 1
        ndet = max(ndet, max(int(x.max()) for _, x in M0.SL.sl['Z']) + 1, max(int(x.max()) for _, x in M0.SL.sl['X']) + 1)
        D = np.zeros((n, ndet), np.uint8)
        for k in range(n):
            D[k, det[ptr[k]:ptr[k + 1]]] = 1
        C = M0.SL.codes(D)
        res = {nm: np.zeros((n, 3)) for nm, _, _, _ in VARIANTS}
        cache = {}
        t0 = time.time()
        for k in range(n):
            key = (C['X'][k].tobytes(), C['Z'][k].tobytes())
            r = cache.get(key)
            if r is None:
                r = {}
                for nm, M in ms.items():
                    info, _ = M.explain({'X': C['X'][k], 'Z': C['Z'][k]})
                    r[nm] = (info['est_cat'], info['pf_X'], info['pf_Z'])
                cache[key] = r
            for nm in res:
                res[nm][k] = r[nm]
        np.savez(o + '.tmp.npz', idx_rec=idx, s=z['s'], F=z['F'], **{'est_' + nm: res[nm][:, 0] for nm in res},
                 **{'pfX_' + nm: res[nm][:, 1] for nm in res}, **{'pfZ_' + nm: res[nm][:, 2] for nm in res})
        os.replace(o + '.tmp.npz', o)
        print('%s: %d rec shots, %d distinct codes, %.0fs' % (base, n, len(cache), time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
