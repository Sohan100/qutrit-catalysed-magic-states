"""Exhaustive single-fault test of the pass (protosim engine `single` mode, as studies/BB/soft2/code/single.py).

Every location of the PIR, main and offline-factory alike (a factory fault acts on the first attempt of its block,
R12R engine convention), times every Pauli of its channel, one fault per shot, abort=1, dump=1.  A fault passes if
its shot is rejected (aborted at a post-selected detector, rejected by the catalyst rule, lambda != 1) or accepted
with 1 - F <= 1e-6 after the decoder's correction.  Shots with no detector at all are the engine's strict
acceptances (it reports any with F < 1 - 1e-9 as faults_bad).  Every other row is decoded with joint GARI-NMS-8 here;
the forced gap of the accepted rows is computed in a second step (single72_gap.py) and the verdict at each cut comes
from score72.py.

    python single72.py <pir> <q> <out_stem>
writes <out_stem>.npz: per fault loc, k (Pauli index), op, tick, blk, status (0 strict-accepted, 1 decoded,
2 aborted, 3 catalyst rule, 4 lambda), F (strict F or decoded F), pred, its, nconv, wab, nev, syn (packed, decoded
rows), plus the engine summary.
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
OPS = {}


def main():
    pir, q, stem = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    raw = stem + '.raw.jsonl'
    t0 = time.time()
    eng = subprocess.run([ENGINE, pir, 'single', 'samples=1', 'dump=1', 'abort=1', 'out=' + raw],
                         capture_output=True, text=True, check=True)
    summ = json.loads(eng.stdout.replace('\n', ''))
    print('engine', summ, '%.0fs' % (time.time() - t0), flush=True)
    R = Rows(pir)
    loc, kk, tick, blk, st, F = [], [], [], [], [], []
    opname = []
    dec_rows, dec_pos = [], []
    with open(raw) as fh:
        for i, line in enumerate(fh):
            try:
                d = json.loads(line)
            except json.JSONDecodeError:
                d = json.loads(line.rstrip() + '}')
            sh = d['shot']
            loc.append(d['loc'])
            kk.append(d['k'])
            tick.append(d['tick'])
            blk.append(d['blk'])
            opname.append(d['op'])
            if sh['st'] == 'accepted':
                st.append(0)
                F.append(sh.get('F', 1.0))
            elif sh['st'] == 'aborted':
                st.append(2)
                F.append(np.nan)
            else:
                st.append(1)
                F.append(np.nan)
                dec_rows.append(sh)
                dec_pos.append(i)
    st = np.array(st, dtype=np.int8)
    F = np.array(F)
    sh = R.load(dec_rows)
    assert sh['D'].shape[0] == len(dec_pos)
    pos = np.array(dec_pos, dtype=np.int64)
    rej_cat = ~sh['catok'] | sh['ps_fired']
    rej_lam = ~rej_cat & (sh['lam'] != 1)
    st[pos[rej_cat]] = 3
    st[pos[rej_lam]] = 4
    okm = sh['ok']
    M = JointMirror(pir, q)
    G = GariJoint(M.dem(), M.typ)
    idx = np.flatnonzero(okm)
    syn = M.syndromes(sh['D'][idx])
    a0, b0 = M.frame_obs(sh['fx'][idx], sh['fz'][idx])
    g = G.decode(syn)
    Fd = fidelity(sh['psi'][idx], a0 ^ g['pred'][:, 0], b0 ^ g['pred'][:, 1])
    F[pos[idx]] = Fd
    n = len(st)
    out = dict(loc=np.array(loc), k=np.array(kk), tick=np.array(tick), blk=np.array(blk), op=np.array(opname),
               status=st, F=F, dpos=pos[idx], pred=g['pred'], its=g['its'], nconv=g['nconv'], wab=g['wab'],
               nev=syn.sum(axis=1), syn=np.packbits(syn, axis=1), nd=M.nd, a0=a0, b0=b0, psi=sh['psi'][idx],
               engine=json.dumps(summ), q=q)
    np.savez_compressed(stem + '.npz', **out)
    os.remove(raw)
    bad = (st <= 1) & (1 - F > 1e-6)
    print(json.dumps(dict(faults=n, strict_accepted=int((st == 0).sum()), decoded=int((st == 1).sum()),
                          aborted=int((st == 2).sum()), cat_rule=int((st == 3).sum()), lam=int((st == 4).sum()),
                          wrong_after_decoding=int(bad.sum()), strict_bad=int(((st == 0) & (1 - F > 1e-6)).sum()),
                          seconds=round(time.time() - t0))), flush=True)
    if bad.any():
        for i in np.flatnonzero(bad)[:40]:
            print('BAD loc %d k %d op %s tick %d blk %d status %d F %.4f' % (loc[i], kk[i], opname[i], tick[i],
                                                                             blk[i], st[i], F[i]))


if __name__ == '__main__':
    main()
