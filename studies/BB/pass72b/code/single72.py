"""Exhaustive single-fault test of pass72b (engine `single` mode), with several draws of the random ideal outcomes.

Every location of the PIR times every Pauli of its channel, one fault per shot, `samples` shots per fault with
different random ideal outcomes (the review found one draw too weak), abort=1. A shot is rejected if it aborts at a
post-selected detector (status 2), fails the tl2s catalyst rule (3), has a nonzero final catalyst X syndrome (4) or
lambda != 1 (5). Every other shot is accepted (0) and decoded with joint GARI-NMS-8; the fault fails if an accepted
shot has 1 - F > 1e-6 after the decoder's correction. The engine runs in chunks of locations whose raw dumps are
deleted after processing, so the disk holds one chunk at a time.

    python single72.py <pir> <q> <out_stem> <samples> <seed> [task_id ntasks]
writes <out_stem>.t<task>.npz: per shot loc, k, sample, op, tick, status, F (nan when rejected), nev (mirror events of
accepted shots), plus the engine summaries.
"""
import json
import os
import subprocess
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from accept72 import Rows  # noqa: E402
from mirror72 import JointMirror  # noqa: E402
from gari72 import GariJoint  # noqa: E402
from post.decoders import fidelity  # noqa: E402

ENGINE = '@QCAT_ROOT@/studies/R12R_rtcorr/engine/protosim_r12'
CHUNK = int(os.environ.get('SF_CHUNK', '1500'))     # locations per engine call


def nloc_of(pir):
    return int(json.load(open(pir[:-4] + '.meta.json'))['nloc'])


def main():
    pir, q, stem, samples, seed = sys.argv[1], float(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    task, ntasks = (int(sys.argv[6]), int(sys.argv[7])) if len(sys.argv) > 7 else (0, 1)
    nloc = nloc_of(pir)
    chunks = [(lo, min(nloc, lo + CHUNK)) for lo in range(0, nloc, CHUNK)]
    mine = [c for i, c in enumerate(chunks) if i % ntasks == task]
    R = Rows(pir)
    if not os.environ.get('SF_NODEC'):
        M = JointMirror(pir, q)
        G = GariJoint(M.dem(), M.typ)
    cache = {}
    t0 = time.time()
    cols = {k: [] for k in ('loc', 'k', 'sample', 'op', 'tick', 'status', 'F', 'nev')}
    engs = []
    raw = '%s.t%d.raw.jsonl' % (stem, task)
    for ci, (lo, hi) in enumerate(mine):
        # the run seed restarts the engine RNG in every chunk (different faults, so the draws stay independent)
        eng = subprocess.run([ENGINE, pir, 'single', 'samples=%d' % samples, 'dump=1', 'abort=1',
                              'seed=%d' % seed, 'loc_lo=%d' % lo, 'loc_hi=%d' % hi, 'out=' + raw],
                             capture_output=True, text=True, check=True)
        engs.append(json.loads(eng.stdout.replace('\n', '')))
        heads, rows = [], []
        with open(raw) as fh:
            for line in fh:
                try:
                    d = json.loads(line)
                except json.JSONDecodeError:
                    d = json.loads(line.rstrip() + '}')
                heads.append({kk: d[kk] for kk in ('loc', 'k', 'sample', 'op', 'tick')})
                rows.append(d['shot'])
        os.remove(raw)
        n = len(heads)
        st = np.full(n, -1, dtype=np.int8)
        F = np.full(n, np.nan)
        nev = np.full(n, -1, dtype=np.int32)
        live = [i for i, r in enumerate(rows) if r.get('st') in ('accepted', 'completed') and 'fin' in r]
        for i, r in enumerate(rows):
            if r.get('st') == 'aborted':
                st[i] = 2
        if live:
            sh = R.load([rows[i] for i in live])
            pos = np.array(live)
            ps = sh['ps_fired']
            code = np.zeros(len(live), dtype=np.int8)
            code[sh['lam'] != 1] = 5
            code[~sh['syn0']] = 4
            code[~sh['tl']] = 3
            code[ps] = 2
            st[pos] = code
            idx = np.flatnonzero(code == 0)
            if len(idx) and not os.environ.get('SF_NODEC'):
                syn = M.syndromes(sh['D'][idx])
                a0, b0 = M.frame_obs(sh['fx'][idx], sh['fz'][idx])
                # GARI once per distinct syndrome (the three draws of a fault and many faults share one); a cached
                # syndrome gets the prediction of its first decode
                pred = np.zeros((len(idx), 2), dtype=np.uint8)
                packed = np.packbits(syn, axis=1)
                keys = [r.tobytes() for r in packed]
                new_rows = {}
                for i_, key in enumerate(keys):
                    if key not in cache and key not in new_rows and syn[i_].any():
                        new_rows[key] = i_
                if new_rows:
                    sel = np.array(list(new_rows.values()))
                    g = G.decode(syn[sel])
                    for key, pr in zip(new_rows, g['pred']):
                        cache[key] = pr
                for i_, key in enumerate(keys):
                    if key in cache:
                        pred[i_] = cache[key]
                F[pos[idx]] = fidelity(sh['psi'][idx], a0 ^ pred[:, 0], b0 ^ pred[:, 1])
                nev[pos[idx]] = syn.sum(axis=1)
        bad_status = np.flatnonzero(st < 0)
        assert len(bad_status) == 0, [rows[i].get('st') for i in bad_status[:5]]
        for h in heads:
            cols['loc'].append(h['loc']); cols['k'].append(h['k']); cols['sample'].append(h['sample'])
            cols['op'].append(h['op']); cols['tick'].append(h['tick'])
        cols['status'].append(st); cols['F'].append(F); cols['nev'].append(nev)
        wrong = int(((st == 0) & (1 - F > 1e-6)).sum())
        print('chunk %d/%d locs %d-%d: shots %d, accepted %d, wrong %d, distinct decoded syndromes so far %d, %.0fs' % (
            ci + 1, len(mine), lo, hi, n, int((st == 0).sum()), wrong, len(cache), time.time() - t0), flush=True)
    out = dict(loc=np.array(cols['loc'], dtype=np.int64), k=np.array(cols['k'], dtype=np.int16),
               sample=np.array(cols['sample'], dtype=np.int16), op=np.array(cols['op']),
               tick=np.array(cols['tick'], dtype=np.int32),
               status=np.concatenate(cols['status']) if cols['status'] else np.zeros(0, np.int8),
               F=np.concatenate(cols['F']) if cols['F'] else np.zeros(0),
               nev=np.concatenate(cols['nev']) if cols['nev'] else np.zeros(0, np.int32),
               engine=json.dumps(engs), q=q, samples=samples, seed=seed, task=task, ntasks=ntasks)
    np.savez_compressed('%s.t%d.npz' % (stem, task), **out)
    st = out['status']
    bad = (st == 0) & (1 - out['F'] > 1e-6)
    print(json.dumps(dict(task=task, shots=int(len(st)), accepted=int((st == 0).sum()), ps=int((st == 2).sum()),
                          tl=int((st == 3).sum()), syn=int((st == 4).sum()), lam=int((st == 5).sum()),
                          wrong=int(bad.sum()), seconds=round(time.time() - t0))), flush=True)
    for i in np.flatnonzero(bad)[:40]:
        print('BAD loc %d k %d sample %d op %s tick %d F %.4f' % (out['loc'][i], out['k'][i], out['sample'][i],
                                                                 out['op'][i], out['tick'][i], out['F'][i]))


if __name__ == '__main__':
    main()
