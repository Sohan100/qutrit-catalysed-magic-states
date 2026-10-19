"""Decoder comparison on the pass alone (agent G3, step 3): matching with a complementary gap (post/mirror.py
make_gap_matching / decode_gap on the production mirrors, both sectors, the lambda twins of the X sector included)
against the production LiftGap2 decoders (t60t / t60b) on the same shots, failure counts at equal yield.

    python3 cmp_pass.py dev17l SI1000 0.001 nchunks out.json
"""
import json
import os
import sys
import time

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
import passdec  # noqa: E402
from post.mirror import make_gap_matching, decode_gap  # noqa: E402
from post.decoders import fidelity  # noqa: E402

YIELDS = (0.5, 0.3, 0.2, 0.1, 0.05, 0.03, 0.02, 0.01, 0.005)


def matching_decode(A, sh, idx):
    out = {}
    for s in 'XZ':
        m = A.m[s]
        if not hasattr(m, 'gap_decoder'):
            make_gap_matching(m, m.flag_cols)
        m.nbad_match = m.notes['gap_nonboundary_obs_components']['count']
        synd = m.syndromes(sh['D'][idx])
        if m.flag_cols:
            synd[:, m.flag_cols] = 0
        out[s] = decode_gap(m, synd)
    fx, fz = sh['fx'][idx], sh['fz'][idx]
    a = (fx[:, A.zbar_pos].sum(axis=1) % 2) ^ out['X'][0]
    b = (fz[:, A.xbar_pos].sum(axis=1) % 2) ^ out['Z'][0]
    F = fidelity(sh['psi'][idx], a, b)
    return dict(F=F, gX=out['X'][1], gZ=out['Z'][1], pX=out['X'][0], pZ=out['Z'][0])


def at_yields(score, bad, n_total):
    """score: higher = better.  Failures and P among the best ceil(Y n_total) shots."""
    o = np.argsort(-score, kind='stable')
    b = bad[o]
    k = np.cumsum(b > 1e-6)
    s = np.cumsum(b)
    rows = []
    for Y in YIELDS:
        n = int(np.ceil(Y * n_total))
        if n > len(b) or n <= 0:
            rows.append(None)
            continue
        rows.append(dict(Y=Y, n=n, k=int(k[n - 1]), P=float(s[n - 1] / n), cut=float(score[o][n - 1])))
    return rows


def main():
    name, noise, p = sys.argv[1], sys.argv[2], sys.argv[3]
    nch = int(sys.argv[4])
    outp = sys.argv[5]
    pir = C.pir_path(name, noise, p)
    kind = C.DESIGNS[name][1]
    chs = C.chunks(name, noise, p)[:nch]
    acc = dict(prod_gap=[], prod_est=[], match_gap=[], bad_prod=[], bad_match=[])
    n_total = 0
    A = None
    lgZ = None
    t0 = time.time()
    for tag, nt, npz, q in chs:
        jl, tmp = C.plain_jsonl(tag)
        try:
            if A is None:
                A = passdec.make_analyzer(pir, float(q))
            A, sh = passdec.load_pass(pir, jl, float(q), A=A)
        finally:
            if tmp:
                os.remove(jl)
        z = np.load(npz)
        idx = np.flatnonzero(sh['ok'])
        assert len(idx) == len(z['F'])
        t1 = time.time()
        mt = matching_decode(A, sh, idx)
        t2 = time.time()
        n_total += nt
        acc['prod_gap'].append(np.minimum(z['gX'], z['gZ']))
        acc['prod_est'].append(-(0.75 * z['pwX'] + z['pwZ']))
        acc['match_gap'].append(np.minimum(mt['gX'], mt['gZ']))
        acc['bad_prod'].append(1 - z['F'])
        acc['bad_match'].append(1 - mt['F'])
        print('%s: %d ok, matching %.0fs, failures at gap 0: production %d matching %d; X decisions differ %d' % (
            os.path.basename(tag), len(idx), t2 - t1, (1 - z['F'] > 1e-6).sum(), (1 - mt['F'] > 1e-6).sum(),
            int(((1 - z['F'] > 1e-6) != (1 - mt['F'] > 1e-6)).sum())), flush=True)
    for k in acc:
        acc[k] = np.concatenate(acc[k])
    res = dict(design=name, noise=noise, p=p, n_total=n_total, n_ok=int(len(acc['bad_prod'])),
               nbad_match=dict(X=int(A.m['X'].nbad_match), Z=int(A.m['Z'].nbad_match)),
               nbad_p=dict(X=A.m['X'].notes['gap_nonboundary_obs_components']['total_probability'],
                           Z=A.m['Z'].notes['gap_nonboundary_obs_components']['total_probability']),
               production_gap=at_yields(acc['prod_gap'], acc['bad_prod'], n_total),
               production_est=at_yields(acc['prod_est'], acc['bad_prod'], n_total),
               matching_gap=at_yields(acc['match_gap'], acc['bad_match'], n_total), seconds=time.time() - t0)
    print(json.dumps(res, indent=1))
    json.dump(res, open(outp, 'w'), indent=1)


if __name__ == '__main__':
    main()
