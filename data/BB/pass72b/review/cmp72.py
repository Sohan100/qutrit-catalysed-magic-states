"""Reviewer: GARI against the unforced Tesseract decode (stage1b.py, beam 8, two orders) on the same accepted shots,
for pass72 and pass72b, with the error class of every GARI failure (1 = observable 0 only, X-type; 2 = observable 1
only, Z-type; 3 = both) and the X-type and Z-type event counts. Tells whether the rise of GARI's failures from pass72
to pass72b is a decoder effect or is also seen by Tesseract.

    python cmp72.py <out json>
"""
import glob
import json
import os
import sys

import numpy as np

sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.decoders import fidelity  # noqa: E402

BB = '@QCAT_ROOT@/data/BB'
DB = 10.0 / np.log(10.0)
res = {}
for tag, pre in (('pass72', 'p72'), ('pass72b', 'p72b')):
    for noise, p in (('SD6', '0.0005'), ('SD6', '0.001'), ('SI1000', '0.0005'), ('SI1000', '0.001')):
        acc = fail = tf = both = 0
        N = 0
        ecls = np.zeros(4, dtype=int)
        tecls = np.zeros(4, dtype=int)
        have_t = True
        gaps = []
        for f in sorted(glob.glob('%s/%s/out/prod/%s.%s.%s.s*.dec.npz' % (BB, tag, pre, noise, p))):
            stem = f[:-8]
            z = np.load(f)
            N += int(z['n_total'])
            Fs = np.stack([fidelity(z['psi'], z['a0'] ^ (c & 1), z['b0'] ^ (c >> 1)) for c in range(4)], axis=1)
            ct = Fs.argmax(axis=1)
            chat = z['pred'][:, 0].astype(int) + 2 * z['pred'][:, 1].astype(int)
            bad = chat != ct
            acc += len(ct)
            fail += int(bad.sum())
            for e in (chat ^ ct)[bad]:
                ecls[e] += 1
            if os.path.exists(stem + '.stage1b.npz'):
                t = np.load(stem + '.stage1b.npz')['tclass'].astype(int)
                tb = t != ct
                tf += int(tb.sum())
                both += int((tb & bad).sum())
                for e in (t ^ ct)[tb]:
                    tecls[e] += 1
            else:
                have_t = False
            if os.path.exists(stem + '.failgap.npz'):
                g = np.load(stem + '.failgap.npz')
                gaps += (g['gap'] * DB).tolist()
        if acc == 0:
            continue
        res['%s %s %s' % (tag, noise, p)] = dict(attempts=N, accepted=acc, gari_fail=fail, gari_rate=fail / acc,
                                                gari_err_class=ecls[1:].tolist(),
                                                tess_fail=tf if have_t else None,
                                                tess_rate=(tf / acc) if have_t else None,
                                                tess_err_class=tecls[1:].tolist() if have_t else None,
                                                both=both if have_t else None,
                                                fail_gap_ge20=int(np.sum(np.array(gaps) >= 20)) if gaps else None,
                                                fail_gap_max=float(np.max(gaps)) if gaps else None)
        print(tag, noise, p, json.dumps(res['%s %s %s' % (tag, noise, p)]), flush=True)
json.dump(res, open(sys.argv[1], 'w'), indent=1)
