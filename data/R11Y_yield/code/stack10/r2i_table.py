"""R2I_compact ablation table: pass alone and pass + growth, components on/off, paired gains/losses and sign tests.

    python3 r2i_table.py <config.json> <out.json>
config: {"designs": {"dev17l": {"noise": "SI1000", "B0": [chunk, ...], "B1": [chunk, ...]}, ...}}
chunk: {"tag": engine chunk stem (inputs: .engine.json, .jsonl.q*.npz),
        "out": output stem of the R2I stages (.r2iC.npz, .r2iV.json, .r2iG.npz),
        "agrowth": optional A growth npz with the production set (out2/<stem>.cand.npz)}
Arms (pass alone): C0 = production (TL2 + LiftGap2, est = 0.75 pwX + pwZ), C1 = + C's recovered shots
(est + est_cat).  Arms (growth): key = min(gX, gZ) [dB]; A1 = ZM (per-class min of production joint matching and ZT
weights), C1 = + recovered shots with key min(gX, gZ, -10 log10 est_cat).  B = circuit (E's real-time correction).
Failures: 1 - F > 1e-6 (exact engine F with the decoder's correction); 90% Poisson limits (dmc_lib.Point).
"""
import glob
import json
import math
import os
import sys

import numpy as np
from scipy.stats import binom


def _first(*ps):
    for p in ps:
        if p and os.path.isdir(p):
            return p
    return None


DMC = _first('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc',
             os.path.expanduser('~/mnt/qcat/root@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc'))
sys.path.insert(0, DMC)
from dmc_lib import Point  # noqa: E402

FAIL = 1e-6
YS = (0.3, 0.25, 0.2, 0.15, 0.1)
PS = (1e-5, 3e-6)
LN10 = math.log(10.0)
INF = 1e300
GROWTH_QR = {'SI1000': 2285.909090909091, 'SD6': 2282.5}
# R7D: growth volume per entering shot scales with the qubits of the grown code (2 D^2 - 1), env STACK_GROWTH_D
_D = int(os.environ.get('STACK_GROWTH_D', '15'))
GROWTH_QR = {k: v * (2 * _D * _D - 1) / 449.0 for k, v in GROWTH_QR.items()}
GROWTH_QR = {k: v + float(os.environ.get('STACK_GROWTH_EXTRA_QR', '0') or 0) for k, v in GROWTH_QR.items()}   # R10A2: pre-round volume


def wdec(W):
    W = np.where(np.isfinite(W), W, INF)
    pred = (W[:, 1] < W[:, 0]).astype(np.uint8)
    lo, hi = W.min(axis=1), W.max(axis=1)
    gap = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
    return pred, gap


def zm(F, WpZ, WtZ, FZt):
    """A's ZM: per-class min of the two decoders' class weights; F of whichever decoder's decision it takes."""
    pZp, _ = wdec(WpZ)
    pZt, _ = wdec(WtZ)
    pZm, gZm = wdec(np.minimum(WpZ, WtZ))
    FZm = np.where(pZm == pZp, F, np.where(pZm == pZt, FZt, np.nan))
    assert not np.isnan(FZm).any()
    return gZm, FZm


def load_chunk(c, noise):
    tag, out = c['tag'], c.get('out', c['tag'])
    eng = json.load(open(tag + '.engine.json'))['agg']
    nt = int(eng['shots'])
    q = sorted(glob.glob(tag + '.jsonl.q*.npz'))
    z = np.load(q[0])
    r = dict(n_total=nt, eng=eng)
    est = 0.75 * z['pwX'] + z['pwZ']
    n_ok = len(est)
    r['pass_prod'] = dict(key=est, bad=1 - z['F'], gX=z['gX'], gZ=z['gZ'])
    cpath = c.get('cnpz') or (out + '.r2iC.npz' if os.path.exists(out + '.r2iC.npz') else tag + '.r2iC.npz')   # R10A2 fallback
    cz = None
    if os.path.exists(cpath) and not c.get('noC'):
        try:
            cz = np.load(cpath)
            _ = cz['idx_ok']
        except Exception:
            cz = None
    r['idx_ok'] = np.arange(n_ok)
    if cz is not None:
        assert int(cz['n_ok']) == n_ok, ('C npz vs t60t', int(cz['n_ok']), n_ok)
        idx_ok = cz['idx_ok']
        r['idx_ok'] = idx_ok
        if 'idx_rec' in cz.files:
            r['pass_rec'] = dict(key=0.75 * cz['pwX'] + cz['pwZ'] + cz['est_cat'], bad=1 - cz['F'], idx=cz['idx_rec'],
                                 est_cat=cz['est_cat'])
        else:   # no recovered row (Nov 17, strat chunks with 0 faults): the C stage writes no rec arrays
            r['pass_rec'] = dict(key=np.zeros(0), bad=np.zeros(0), idx=np.zeros(0, np.int64), est_cat=np.zeros(0))
    if os.path.exists(out + '.r2iD.npz'):
        dz = np.load(out + '.r2iD.npz')
        r['pass_D'] = dict(sel=dz['sel'], est=dz['est_D'], bad=1 - dz['F_D'], thr=float(dz['thr']))
    _vp = out + '.r2iV.json' if os.path.exists(out + '.r2iV.json') else tag + '.r2iV.json'   # R10A2 fallback
    if os.path.exists(_vp):
        r['vol'] = json.load(open(_vp))
    # growth: production set from the R2I growth stage (p_*) or from A's g3cand npz
    g = None
    if os.path.exists(out + '.r2iG.npz') and not c.get('noC'):
        try:
            g = np.load(out + '.r2iG.npz')
            _ = g.files
        except Exception:
            g = None
    gp = None
    if g is not None and 'p_F' in g.files:
        gp = {k[2:]: g[k] for k in g.files if k.startswith('p_')}
    elif c.get('agrowth') and os.path.exists(c['agrowth']):
        a = np.load(c['agrowth'])
        gp = {k: a[k] for k in ('F', 'gX', 'gZ', 'WpZ', 'WtZ', 'FZt', 'idx')}
    if gp is not None:
        assert len(gp['F']) == n_ok, ('growth set vs t60t', len(gp['F']), n_ok)
        gZm, FZm = zm(gp['F'], gp['WpZ'], gp['WtZ'], gp['FZt'])
        r['grow_prod'] = dict(k0=np.minimum(gp['gX'], gp['gZ']), bad0=1 - gp['F'],
                              k1=np.minimum(gp['gX'], gZm), bad1=1 - FZm)
    if g is not None and 'r_F' in g.files and cz is not None:
        assert np.array_equal(g['r_idx'], cz['idx_rec'])
        gZm, FZm = zm(g['r_F'], g['r_WpZ'], g['r_WtZ'], g['r_FZt'])
        gc = np.where(cz['est_cat'] > 0, -10.0 * np.log10(np.maximum(cz['est_cat'], 1e-300)), 999.0)
        r['grow_rec'] = dict(k0=np.minimum(np.minimum(g['r_gX'], g['r_gZ']), gc), bad0=1 - g['r_F'],
                             k1=np.minimum(np.minimum(g['r_gX'], gZm), gc), bad1=1 - FZm)
    elif g is not None and cz is not None and ('idx_rec' not in cz.files or len(cz['idx_rec']) == 0):
        r['grow_rec'] = dict(k0=np.zeros(0), bad0=np.zeros(0), k1=np.zeros(0), bad1=np.zeros(0))
    return r


def y_at_p(pt, t):
    n = len(pt.est)
    if not n:
        return None
    P = pt.cs[1:] / np.arange(1, n + 1)
    ok = np.flatnonzero(P <= t)
    return None if not len(ok) else pt.at_n(ok[-1] + 1)


def arm_arrays(chunks, arm):
    """(score lower = better, bad, ids) of an arm over a list of loaded chunks; ids = (chunk index, record id)."""
    S, B, I = [], [], []
    for ci, r in enumerate(chunks):
        kind, comp = arm
        if kind == 'pass':
            key, bad = r['pass_prod']['key'], r['pass_prod']['bad']
            if 'D' in comp:
                key, bad = key.copy(), bad.copy()
                key[r['pass_D']['sel']] = r['pass_D']['est']
                bad[r['pass_D']['sel']] = r['pass_D']['bad']
            S.append(key)
            B.append(bad)
            I.append(ci * 10 ** 7 + r['idx_ok'] if 'idx_ok' in r else ci * 10 ** 7 + np.arange(len(r['pass_prod']['key'])))
            if 'C' in comp:
                S.append(r['pass_rec']['key'])
                B.append(r['pass_rec']['bad'])
                I.append(ci * 10 ** 7 + r['pass_rec']['idx'])
        else:
            a = '1' if 'A' in comp else '0'
            gp = r['grow_prod']
            S.append(-gp['k' + a])
            B.append(gp['bad' + a])
            I.append(ci * 10 ** 7 + r['idx_ok'])
            if 'C' in comp:
                gr = r['grow_rec']
                S.append(-gr['k' + a])
                B.append(gr['bad' + a])
                I.append(ci * 10 ** 7 + r['pass_rec']['idx'])
    return np.concatenate(S), np.clip(np.concatenate(B), 0, None), np.concatenate(I).astype(np.int64)


def accepted(score, n):
    o = np.argsort(score, kind='stable')
    m = np.zeros(len(score), dtype=bool)
    m[o[:n]] = True
    return m


def sign_p(g, l):
    n = g + l
    if n == 0:
        return 1.0
    return float(min(1.0, 2 * binom.cdf(min(g, l), n, 0.5)))


def volume(chunks, comp, growth, noise, n_acc):
    """qudit-rounds per accepted state for n_acc accepted states over these chunks."""
    if not all('vol' in r for r in chunks) or not n_acc:
        return None
    V = 0.0
    for r in chunks:
        v = r['vol']
        V += v['V_ab'] + (v['V_rows_full'] if 'C' in comp else v['V_rows_tl2'])
        if 'R' in comp:
            V -= v['V_cprep_qubit']
        if growth:
            npa = len(r['pass_prod']['key']) + (len(r['pass_rec']['key']) if 'C' in comp else 0)
            V += GROWTH_QR[noise] * npa
    return V / n_acc


def summarize(chunks, arm, noise):
    s, b, ids = arm_arrays(chunks, arm)
    nt = sum(r['n_total'] for r in chunks)
    pt = Point(s, b, nt)
    out = dict(n_total=nt, n_acc=len(s), Ymax=len(s) / nt, k_all=int((b > FAIL).sum()))
    for Y in YS:
        out['Y%.2f' % Y] = pt.at_yield(Y)
    for P in PS:
        out['P%.0e' % P] = y_at_p(pt, P)
    growth = arm[0] == 'grow'
    comp = arm[1]
    r5 = out['P1e-05']
    out['qr_at_P1e-5'] = volume(chunks, comp, growth, noise, r5['n_acc'] if r5 else 0)
    out['qr_at_P1e-5_restart'] = volume(chunks, comp + 'R', growth, noise, r5['n_acc'] if r5 else 0)
    out['qr_all'] = volume(chunks, comp, growth, noise, len(s))
    return out


def paired(chunks, arm0, arm1):
    s0, b0, i0 = arm_arrays(chunks, arm0)
    s1, b1, i1 = arm_arrays(chunks, arm1)
    nt = sum(r['n_total'] for r in chunks)
    res = {}
    for Y in YS:
        n = int(np.ceil(Y * nt - 1e-9))
        if n > len(s0) or n > len(s1):
            res['Y%.2f' % Y] = None
            continue
        f0 = set(i0[accepted(s0, n) & (b0 > FAIL)].tolist())
        f1 = set(i1[accepted(s1, n) & (b1 > FAIL)].tolist())
        a0 = set(i0[accepted(s0, n)].tolist())
        a1 = set(i1[accepted(s1, n)].tolist())
        g, l = len(f1 - f0), len(f0 - f1)
        res['Y%.2f' % Y] = dict(k0=len(f0), k1=len(f1), gained=g, lost=l, p_sign=sign_p(g, l),
                                changed=len(a1 - a0))
    return res


def unpaired(sum0, sum1):
    """B on/off (different shots): conditional binomial test of k1 vs k0 at each Y given the accepted counts."""
    res = {}
    for Y in YS:
        a, b = sum0.get('Y%.2f' % Y), sum1.get('Y%.2f' % Y)
        if a is None or b is None:
            res['Y%.2f' % Y] = None
            continue
        k0, k1, n0, n1 = a['k'], b['k'], a['n_acc'], b['n_acc']
        n = k0 + k1
        pexp = n1 / (n0 + n1)
        if n == 0:
            p = 1.0
        else:
            lo = binom.cdf(k1, n, pexp)
            hi = binom.sf(k1 - 1, n, pexp)
            p = float(min(1.0, 2 * min(lo, hi)))
        res['Y%.2f' % Y] = dict(k0=k0, k1=k1, p_two_sided=p)
    return res


def main():
    cfg = json.load(open(sys.argv[1]))
    out = {}
    for design, d in cfg['designs'].items():
        noise = d['noise']
        res = {}
        loaded = {}
        for B in sorted(k for k in d if k.startswith('B')):
            ch = []
            for c in d.get(B, []):
                try:
                    ch.append(load_chunk(c, noise))
                except Exception as e:
                    print('skip', c['tag'], repr(e)[:200])
            loaded[B] = ch
        for B, ch in loaded.items():
            if not ch:
                continue
            hasC = all('pass_rec' in r for r in ch)
            hasG = all('grow_prod' in r for r in ch)
            hasGC = hasG and all('grow_rec' in r for r in ch)
            hasD = all('pass_D' in r for r in ch)
            arms = [('pass', '')] + ([('pass', 'C')] if hasC else [])
            if hasD:
                arms += [('pass', 'D')] + ([('pass', 'CD')] if hasC else [])
            if hasG:
                arms += [('grow', ''), ('grow', 'A')]
            if hasGC:
                arms += [('grow', 'C'), ('grow', 'CA')]
            ncp = sum(r['vol']['n_cprep'] for r in ch) if all('vol' in r for r in ch) else None
            res[B] = dict(n_chunks=len(ch), n_total=sum(r['n_total'] for r in ch), n_cprep=ncp,
                          arms={'%s:%s' % a: summarize(ch, a, noise) for a in arms})
            pr = {}
            if hasC:
                pr['pass: C vs prod'] = paired(ch, ('pass', ''), ('pass', 'C'))
            if hasD:
                pr['pass: D vs prod'] = paired(ch, ('pass', ''), ('pass', 'D'))
                if hasC:
                    pr['pass: CD vs C'] = paired(ch, ('pass', 'C'), ('pass', 'CD'))
            if hasG:
                pr['grow: A vs prod'] = paired(ch, ('grow', ''), ('grow', 'A'))
            if hasGC:
                pr['grow: C vs prod'] = paired(ch, ('grow', ''), ('grow', 'C'))
                pr['grow: CA vs A'] = paired(ch, ('grow', 'A'), ('grow', 'CA'))
                pr['grow: CA vs C'] = paired(ch, ('grow', 'C'), ('grow', 'CA'))
                pr['grow: CA vs prod'] = paired(ch, ('grow', ''), ('grow', 'CA'))
            res[B]['paired'] = pr
        for B0 in [k for k in res if k.startswith('B0')]:
            if 'B1' not in res:
                continue
            bb = {}
            for a in res[B0]['arms']:
                if a in res['B1']['arms']:
                    bb[a] = unpaired(res[B0]['arms'][a], res['B1']['arms'][a])
            res['B1 vs ' + B0] = bb
        out[design] = res
    json.dump(out, open(sys.argv[2], 'w'), indent=1, default=lambda x: x if not isinstance(x, np.generic) else x.item())
    print(fmt_tables(out))


def _cell(r):
    if r is None:
        return '-'
    if r['k'] == 0:
        return '<%.1e (0)' % r['P_hi']
    return '%.1e (%d)' % (r['P'], r['k'])


def _ycell(r):
    if r is None:
        return '-'
    return '%.3f (%d)' % (r['A'], r['k'])


def fmt_tables(out):
    L = []
    for design, res in out.items():
        for B in sorted(k for k in res if k.startswith('B') and ' vs ' not in k):
            ncp = res[B].get('n_cprep')
            L.append('== %s %s: %d chunks, %d attempts%s' % (design, B, res[B]['n_chunks'], res[B]['n_total'],
                     (', restart factor on Y %.3f' % (res[B]['n_total'] / (res[B]['n_total'] - ncp))) if ncp else ''))
            L.append('%-8s %7s %6s | %s | %s | qr@1e-5 (restart) | qr all' % (
                'arm', 'Ymax', 'k_all', ' | '.join('P@Y=%.2f   ' % y for y in YS), ' | '.join('Y@P=%.0e   ' % p for p in PS)))
            for a, s in res[B]['arms'].items():
                L.append('%-8s %.4f %6d | %s | %s | %s (%s) | %s' % (
                    a, s['Ymax'], s['k_all'], ' | '.join('%-12s' % _cell(s['Y%.2f' % y]) for y in YS),
                    ' | '.join('%-12s' % _ycell(s['P%.0e' % p]) for p in PS),
                    ('%.0f' % s['qr_at_P1e-5']) if s['qr_at_P1e-5'] else '-',
                    ('%.0f' % s['qr_at_P1e-5_restart']) if s['qr_at_P1e-5_restart'] else '-',
                    ('%.0f' % s['qr_all']) if s['qr_all'] else '-'))
            for name, pr in res[B]['paired'].items():
                cells = []
                for y in YS:
                    c = pr['Y%.2f' % y]
                    cells.append('-' if c is None else '%d->%d (+%d -%d, p=%.2g)' % (c['k0'], c['k1'], c['gained'], c['lost'], c['p_sign']))
                L.append('   %-18s %s' % (name, ' | '.join(cells)))
        for key in [k for k in res if ' vs ' in k]:
            for a, pr in res[key].items():
                cells = []
                for y in YS:
                    c = pr['Y%.2f' % y]
                    cells.append('-' if c is None else '%d vs %d (p=%.2g)' % (c['k0'], c['k1'], c['p_two_sided']))
                L.append('   %s %-10s %s' % (key, a, ' | '.join(cells)))
    return '\n'.join(L)


if __name__ == '__main__':
    main()
