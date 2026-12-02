"""Decode one engine chunk of the pass: catalyst acceptance, joint GARI-NMS-8 on the mirror DEM, exact fidelity.

    python dec72.py <pir> <chunk.jsonl[.gz]> <q> <out.npz>

out.npz (one entry per catalyst-accepted row, in row order):
  s          shot index in the chunk
  F          exact fidelity after the GARI correction (post/decoders.fidelity of the engine's psi and a, b)
  a0, b0     observable parts of the final frame (zbar . fx, xbar . fz)
  pred       GARI predictions of observables 0 and 1 (run 0 and run 1 of gari72.GariJoint)
  its, nconv, wab   per run: iterations of the selected member (400 = none converged), converged members,
             abstract weight of the selected member (free features for the first stage)
  nev        detection events of the mirror syndrome; nevx, nevz per detector type
  syn        packed mirror syndromes (np.packbits along axis 1), kept for the forced gap
plus n_total (attempts of the chunk from <chunk>.engine.json), n_rows, catalyst losses, q, timing.
"""
import gzip
import json
import os
import sys
import time

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from accept72 import Rows  # noqa: E402
from mirror72 import JointMirror  # noqa: E402
from gari72 import GariJoint  # noqa: E402
from post.decoders import fidelity  # noqa: E402


def read_rows(path):
    op = gzip.open if path.endswith('.gz') else open
    with op(path, 'rt') as fh:
        return [json.loads(l) for l in fh]


def n_total_of(path):
    stem = path[:-3] if path.endswith('.gz') else path
    stem = stem[:-6] if stem.endswith('.jsonl') else stem
    ej = stem + '.engine.json'
    if os.path.exists(ej):
        return int(json.loads(open(ej).read().replace('\n', ''))['agg']['shots'])
    return -1


def decode_rows(pir, rows, q, M=None, G=None):
    R = Rows(pir)
    sh = R.load(rows)
    ok = sh['ok']
    idx = np.flatnonzero(ok)
    M = M or JointMirror(pir, q)
    G = G or GariJoint(M.dem(), M.typ)
    syn = M.syndromes(sh['D'][idx])
    a0, b0 = M.frame_obs(sh['fx'][idx], sh['fz'][idx])
    t0 = time.process_time()
    g = G.decode(syn)
    pred = g['pred']
    tdec = time.process_time() - t0
    F = fidelity(sh['psi'][idx], a0 ^ pred[:, 0], b0 ^ pred[:, 1]) if len(idx) else np.zeros(0)
    res = dict(s=sh['s'][idx], F=F, a0=a0, b0=b0, pred=pred, its=g['its'], nconv=g['nconv'], wab=g['wab'],
               nev=syn.sum(axis=1), nevx=syn[:, M.typ == 1].sum(axis=1), nevz=syn[:, M.typ == 0].sum(axis=1),
               syn=np.packbits(syn, axis=1), nd=M.nd, n_rows=sh['nrows'], n_completed=len(ok),
               ps_fired=int(sh['ps_fired'].sum()), cat_rej=int((~sh['catok'] & ~sh['ps_fired']).sum()),
               lam_rej=int(((sh['lam'] != 1) & sh['catok'] & ~sh['ps_fired']).sum()), q=q, t_gari=tdec,
               psi=sh['psi'][idx])
    return res, M, G


if __name__ == '__main__':
    pir, chunk, q, out = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
    t0 = time.time()
    rows = read_rows(chunk)
    res, M, G = decode_rows(pir, rows, q)
    res['n_total'] = n_total_of(chunk)
    np.savez_compressed(out, **res)
    F = res['F']
    print(json.dumps(dict(chunk=os.path.basename(chunk), n_total=res['n_total'], rows=res['n_rows'],
                          ok=int(len(F)), fail=int((1 - F > 1e-6).sum()),
                          nonconv=int((res['nconv'] == 0).any(axis=1).sum()), ms_per_shot=1e3 * res['t_gari'] / max(1, len(F)),
                          wall=round(time.time() - t0, 1))))
