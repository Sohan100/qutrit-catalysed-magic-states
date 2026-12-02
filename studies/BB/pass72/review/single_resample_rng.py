"""Reviewer: repeat pass72's exhaustive single-fault test with new draws of the random ideal outcomes.

pass72's single72.py ran the engine's `single` mode with samples=1 and the default seed. A fault that fails only for
some outcome draws could slip through one draw. Here every location and Pauli runs `samples` more times with another
seed, in chunks of locations (one raw file, overwritten per chunk), and every non-strict row goes through the same
acceptance (accept72.Rows) and joint GARI-NMS-8 decoder (gari72) as pass72. Prints the totals and any failing fault.

    python single_resample.py <pir> <q> <samples> <seed> <chunk locations> [<first loc> <end loc>]
"""
import json
import os
import subprocess
import sys
import time

import numpy as np

C = '@QCAT_ROOT@/studies/BB/pass72/code'
sys.path.insert(0, C)
from accept72 import Rows  # noqa: E402
from mirror72 import JointMirror  # noqa: E402
from gari72 import GariJoint  # noqa: E402
from post.decoders import fidelity  # noqa: E402

ENGINE = '@QCAT_ROOT@/studies/R12R_rtcorr/engine/protosim_r12'
R_DIR = os.path.dirname(os.path.abspath(__file__))


def main():
    pir, q, samples, seed, step = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), int(sys.argv[5])
    meta = json.load(open(pir[:-4] + '.meta.json'))
    nloc = int(meta['nloc'])
    lo0 = int(sys.argv[6]) if len(sys.argv) > 6 else 0
    nloc = min(nloc, int(sys.argv[7])) if len(sys.argv) > 7 else nloc
    raw = os.path.join(R_DIR, 'tmp', 'single_resample_%s_%d.jsonl' % (os.path.basename(pir)[:-4], lo0))
    R = Rows(pir)
    M = JointMirror(pir, q)
    G = GariJoint(M.dem(), M.typ)
    tot = dict(rows=0, strict=0, strict_bad=0, aborted=0, completed=0, catrule=0, lam=0, decoded=0, wrong=0)
    bad = []
    t0 = time.time()
    for lo in range(lo0, nloc, step):
        hi = min(nloc, lo + step)
        eng = subprocess.run([ENGINE, pir, 'single', 'samples=%d' % samples, 'seed=%d' % (seed + lo), 'dump=1',
                              'abort=1', 'loc_lo=%d' % lo, 'loc_hi=%d' % hi, 'out=' + raw],
                             capture_output=True, text=True, check=True)
        summ = json.loads(eng.stdout.replace('\n', ''))
        tot['strict_bad'] += int(summ['faults_bad'])
        rows, ids = [], []
        with open(raw) as fh:
            for line in fh:
                try:
                    d = json.loads(line)
                except json.JSONDecodeError:
                    d = json.loads(line.rstrip() + '}')
                tot['rows'] += 1
                st = d['shot']['st']
                if st == 'accepted':
                    tot['strict'] += 1
                elif st == 'aborted':
                    tot['aborted'] += 1
                else:
                    tot['completed'] += 1
                    rows.append(d['shot'])
                    ids.append((d['loc'], d['k'], d.get('sample', 0), d['op'], d['tick'], d['blk']))
        if rows:
            sh = R.load(rows)
            rej_cat = ~sh['catok'] | sh['ps_fired']
            rej_lam = ~rej_cat & (sh['lam'] != 1)
            tot['catrule'] += int(rej_cat.sum())
            tot['lam'] += int(rej_lam.sum())
            idx = np.flatnonzero(sh['ok'])
            tot['decoded'] += len(idx)
            if len(idx):
                syn = M.syndromes(sh['D'][idx])
                a0, b0 = M.frame_obs(sh['fx'][idx], sh['fz'][idx])
                g = G.decode(syn)
                F = fidelity(sh['psi'][idx], a0 ^ g['pred'][:, 0], b0 ^ g['pred'][:, 1])
                w = np.flatnonzero(1 - F > 1e-6)
                tot['wrong'] += len(w)
                for i in w:
                    bad.append(list(ids[idx[i]]) + [float(F[i])])
        print('locs %d-%d done, %.0fs, totals %s' % (lo, hi, time.time() - t0, json.dumps(tot)), flush=True)
    print('FINAL', json.dumps(dict(pir=pir, samples=samples, seed=seed, **tot)))
    for b in bad[:50]:
        print('BAD', b)


if __name__ == '__main__':
    main()
