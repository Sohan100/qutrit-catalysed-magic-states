"""R6A_decide copy of R3G_gapcap/code/hotab.py (cloud version), only the library paths also cover the laptop sandbox.

R3G_gapcap tables: the current best growth decoder (ZM in Z, C's recovered shots, on the given circuits) against
candidates on the same shots: the pass-part gap cap (u hand-over, margin m) and the wide hand-over enumeration
(xfix.py) for the shots with |R| > 6.  Counted failures (1 - F > 1e-6), 90% Poisson limits (dmc_lib.Point), paired
gains and losses with two-sided sign tests.

    python3 hotab.py <config.json> [--json out.json]
config: {"groups": {"<name>": [{"prod": {"ref": npz (A cand or R2I r2iG), "pu": npz, "xf": npz},
                                 "rec": {"ref": r2iG npz, "c": r2iC npz, "pu": npz, "xf": npz} or null,
                                 "n_total": int, "tag": str}]}, "margins": [..], "ys": [..]}
"""
import argparse
import json
import math
import os
import sys

import numpy as np
from scipy.stats import binom

for _p in ('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', os.path.expanduser('~/mnt/qcat/root/tmp/claude-0/scratch/c25/dmc')):
    if os.path.isdir(_p):
        sys.path.insert(0, _p)
for _p in ('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim', os.path.expanduser('~/mnt/qcat/root/home/claude/work/protosim')):
    if os.path.isdir(_p):
        sys.path.insert(0, _p)
from dmc_lib import Point  # noqa: E402
from post.decoders import fidelity  # noqa: E402

LN10 = math.log(10.0)
INF = 1e300
FAIL = 1e-6


def wdec(W, ov=None):
    W = np.where(np.isfinite(W), W, INF)
    pred = (W[:, 1] < W[:, 0]).astype(np.uint8)
    lo, hi = W.min(axis=1), W.max(axis=1)
    gap = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
    if ov is not None:
        gap = np.where(ov, 0.0, gap)
    return pred, gap


def set_arrays(ref, pre, cz=None, pu=None, xf=None, check=None):
    """Per-shot arrays of one set (production pre='' or 'p_', recovered 'r_'): base key and bad (CA arm), the
    u-variant pass-part gaps, and the xfix version (key, bad)."""
    z = np.load(ref)
    g = lambda k: z[pre + k]  # noqa: E731
    F, WpZ, WtZ, FZt = g('F'), g('WpZ'), g('WtZ'), g('FZt')
    gX = g('gX')
    pZp, _ = wdec(WpZ)
    pZt, _ = wdec(WtZ)
    pZm, gZm = wdec(np.minimum(WpZ, WtZ))
    FZm = np.where(pZm == pZp, F, np.where(pZm == pZt, FZt, np.nan))
    assert not np.isnan(FZm).any()
    n = len(F)
    gc = np.full(n, 999.0)
    if cz is not None:
        c = np.load(cz)
        est = c['est_cat']
        assert len(est) == n
        gc = np.where(est > 0, -10.0 * np.log10(np.maximum(est, 1e-300)), 999.0)
    key = np.minimum(np.minimum(gX, gZm), gc)
    out = dict(key=key, bad=1 - FZm, gX=gX, gZm=gZm, gc=gc)
    if pu is not None:
        p = np.load(pu)
        assert len(p['gpuX']) == n
        out['gpX'], out['gpZ'] = p['gpuX'], p['gpuZ']
    if xf is not None:
        x = np.load(xf)
        key2, bad2 = key.copy(), (1 - FZm).copy()
        nchg = 0
        if len(x['pos']):
            pos = x['pos']
            obsX, obsZ, psi = x['obsX'].astype(np.uint8), x['obsZ'].astype(np.uint8), x['psi']
            pX6, gX6 = wdec(x['W6X'], x['ov6X'])
            pXw, gXw = wdec(x['WwX'], x['ovwX'])
            # Z: the wide split replaces ZT's weights in the per-class min with production joint matching
            fresh = bool(int(x['fresh'])) if 'fresh' in x.files else False
            Wp = x['WpZc'] if fresh else WpZ[pos]
            pZ6, gZ6 = wdec(np.minimum(Wp, x['W6Z']))
            pZw, gZw = wdec(np.minimum(Wp, x['WwZ']))
            ovZ6 = x['ov6Z'] & (np.minimum(Wp, x['W6Z']) == x['W6Z']).all(axis=1)
            F6 = fidelity(psi, (obsX ^ pX6).astype(np.uint8), (obsZ ^ pZ6).astype(np.uint8))
            mism = int((np.abs(F6 - FZm[pos]) > 1e-9).sum())
            if check is not None and not fresh:
                check.append(mism)
            Fw = fidelity(psi, (obsX ^ pXw).astype(np.uint8), (obsZ ^ pZw).astype(np.uint8))
            # only the re-decoded sectors change; the other sector keeps the reference gap
            gXn = np.where(x['selX'], gXw, gX[pos])
            gZn = np.where(x['selZ'], gZw, gZm[pos])
            key2[pos] = np.minimum(np.minimum(gXn, gZn), gc[pos])
            bad2[pos] = 1 - Fw
            if fresh:
                # the reference was sampled elsewhere: both arms use this run's own growth sample on these shots
                gX6n = np.where(x['selX'], gX6, gX[pos])
                gZ6n = np.where(x['selZ'], gZ6, gZm[pos])
                # a sector that was not re-decoded keeps its rmax-6 decode of this sample in both arms
                gXn = np.where(x['selX'], gXw, gX6)
                gZn = np.where(x['selZ'], gZw, gZ6)
                pXw2 = np.where(x['selX'], pXw, pX6)
                pZw2 = np.where(x['selZ'], pZw, pZ6)
                Fw = fidelity(psi, (obsX ^ pXw2).astype(np.uint8), (obsZ ^ pZw2).astype(np.uint8))
                out['fresh_base'] = (pos, np.minimum(np.minimum(gX6, gZ6), gc[pos]), 1 - F6)
                key2[pos] = np.minimum(np.minimum(gXn, gZn), gc[pos])
                bad2[pos] = 1 - Fw
            nchg = int(((pXw != pX6) | (pZw != pZ6)).sum())
        out['key_xf'], out['bad_xf'], out['nchg_xf'] = key2, bad2, nchg
        if 'fresh_base' in out:
            p_, k_, b_ = out.pop('fresh_base')
            out['key'] = out['key'].copy(); out['bad'] = out['bad'].copy()
            out['key'][p_] = k_
            out['bad'][p_] = b_
            if 'gpX' in out:
                del out['gpX'], out['gpZ']
    return out


def chunk_arrays(c, check):
    pre_p = 'p_' if 'p_F' in np.load(c['prod']['ref']).files else ''
    S = [set_arrays(c['prod']['ref'], pre_p, None, c['prod'].get('pu'), c['prod'].get('xf'), check)]
    if c.get('rec'):
        r = c['rec']
        S.append(set_arrays(r['ref'], 'r_', r['c'], r.get('pu'), r.get('xf'), check))
    return S


def arm(chunks, kind, m=0.0):
    ks, bs, ids = [], [], []
    for ci, sets in enumerate(chunks):
        for si, s in enumerate(sets):
            if kind == 'base':
                k, b = s['key'], s['bad']
            elif kind == 'ucap':
                k, b = np.minimum(s['key'], np.minimum(s['gpX'], s['gpZ']) + m), s['bad']
            elif kind == 'xf':
                k, b = s['key_xf'], s['bad_xf']
            elif kind == 'xf+ucap':
                k, b = np.minimum(s['key_xf'], np.minimum(s['gpX'], s['gpZ']) + m), s['bad_xf']
            ks.append(k)
            bs.append(b)
            ids.append(ci * 10 ** 7 + si * 10 ** 6 + np.arange(len(k)))
    return np.concatenate(ks), np.clip(np.concatenate(bs), 0, None), np.concatenate(ids)


def y_at_p(pt, t):
    n = len(pt.est)
    if not n:
        return None
    P = pt.cs[1:] / np.arange(1, n + 1)
    ok = np.flatnonzero(P <= t)
    return None if not len(ok) else pt.at_n(ok[-1] + 1)


def accepted(key, n):
    o = np.argsort(-key, kind='stable')
    m = np.zeros(len(key), dtype=bool)
    m[o[:n]] = True
    return m


def sign_p(g, l):
    n = g + l
    return 1.0 if n == 0 else float(min(1.0, 2 * binom.cdf(min(g, l), n, 0.5)))


def table(chunks, nt, arms, ys=(0.3, 0.25, 0.2, 0.15), ps=(1e-5, 3e-6)):
    res = {}
    base = arm(chunks, 'base')
    for name, (kind, m) in arms.items():
        k, b, ids = arm(chunks, kind, m)
        pt = Point(-k, b, nt)
        row = dict(Ymax=len(k) / nt)
        for Y in ys:
            row['P@%.2f' % Y] = pt.at_yield(Y)
        for P in ps:
            row['Y@%.0e' % P] = y_at_p(pt, P)
        if name != 'base':
            pr = {}
            for Y in ys:
                n = int(np.ceil(Y * nt - 1e-9))
                if n > len(k):
                    continue
                a0, a1 = accepted(base[0], n), accepted(k, n)
                f0 = set(base[2][a0 & (base[1] > FAIL)].tolist())
                f1 = set(ids[a1 & (b > FAIL)].tolist())
                gnd, lst = len(f1 - f0), len(f0 - f1)
                pr['%.2f' % Y] = dict(k0=len(f0), k1=len(f1), gained=gnd, lost=lst, p=sign_p(gnd, lst),
                                      changed=int((a0 != a1).sum() // 2))
            row['paired'] = pr
        res[name] = row
    return res


def fmt(res, ys=(0.3, 0.25, 0.2, 0.15), ps=(1e-5, 3e-6)):
    L = []
    for name, row in res.items():
        cells = []
        for Y in ys:
            r = row['P@%.2f' % Y]
            cells.append('-' if r is None else ('%.1e (%d)' % (r['P'], r['k']) if r['k'] else '<%.1e (0)' % r['P_hi']))
        for P in ps:
            r = row['Y@%.0e' % P]
            cells.append('-' if r is None else '%.3f (%d)' % (r['A'], r['k']))
        L.append('%-12s Ymax %.3f | %s' % (name, row['Ymax'], ' | '.join(cells)))
        if 'paired' in row:
            L.append('      paired vs base: ' + ' | '.join('Y%s %d->%d (+%d -%d, p=%.2g, chg %d)' % (
                Y, c['k0'], c['k1'], c['gained'], c['lost'], c['p'], c['changed']) for Y, c in row['paired'].items()))
    return '\n'.join(L)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('config')
    ap.add_argument('--json', default=None)
    a = ap.parse_args()
    cfg = json.load(open(a.config))
    out = {}
    for gname, chs in cfg['groups'].items():
        check = []
        chunks = [chunk_arrays(c, check) for c in chs]
        nt = sum(int(c['n_total']) for c in chs)
        arms = {'base': ('base', 0)}
        for m in cfg.get('margins', []):
            arms['ucap m%g' % m] = ('ucap', m)
        if all(all('key_xf' in s for s in sets) for sets in chunks):
            arms['xfix'] = ('xf', 0)
            nch = sum(s['nchg_xf'] for sets in chunks for s in sets)
            print('%s: xfix decisions changed %d, F check mismatches %s' % (gname, nch, sum(check)))
        res = table(chunks, nt, arms)
        out[gname] = dict(n_total=nt, n_chunks=len(chs), rows=res)
        print('== %s: %d chunks, %d attempts' % (gname, len(chs), nt))
        print(fmt(res))
    if a.json:
        json.dump(out, open(a.json, 'w'), indent=1, default=lambda x: x.item() if isinstance(x, np.generic) else str(x))
