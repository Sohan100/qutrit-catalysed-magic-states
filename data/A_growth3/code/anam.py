"""Candidate scores from cand npz files (paired with production on the same shots).
Z: prod (joint matching), ZT (split + transients, overflow -> prod), ZM (per-class min of the two).
X (files with WX/WXh/psi): prod (XSplit), XH (JHyb), XM (per-class min of XSplit and JHyb)."""
import numpy as np, glob, sys, os, argparse
sys.path.insert(0, next(p for p in ('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', os.path.expandvars('$HOME/mnt/qcat/root/tmp/claude-0/scratch/c25/dmc')) if os.path.isdir(p)))
from dmc_lib import Point, fmt
LN10 = np.log(10.0)
INF = 1e300
def load(files):
    zs = []
    for f in files:
        try:
            z = np.load(f)
            _ = z['F'], z['n_total']
            zs.append(dict((k, z[k]) for k in z.files))
        except Exception as e:
            print('skip unreadable', f, e)
    files = None
    nt = sum(int(z['n_total']) for z in zs)
    keys = set(zs[0].keys())
    for z in zs: keys &= set(z.keys())
    d = {k: np.concatenate([z[k] for z in zs]) for k in keys if k not in ('n_total', 'n_records', 'seed', 'n_amb')}
    d['chunk'] = np.concatenate([np.full(len(z['F']), i) for i, z in enumerate(zs)])
    return d, nt
def wdec(W):
    W = np.where(np.isfinite(W), W, INF)
    pred = (W[:, 1] < W[:, 0]).astype(np.uint8)
    lo, hi = W.min(axis=1), W.max(axis=1)
    gap = np.where(lo >= INF / 2, 0.0, np.where(hi >= INF / 2, 999.0, (hi - lo) * 10.0 / LN10))
    return pred, gap
def fid(psi, a, b):
    sys.path.insert(0, next(p for p in ('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim', os.path.expandvars('$HOME/mnt/qcat/root/home/claude/work/protosim')) if os.path.isdir(p)))
    from post.decoders import fidelity
    return fidelity(psi, a.astype(np.uint8), b.astype(np.uint8))
def cands(d):
    out = {}
    ov = d['ovZ'].astype(bool)
    gX, F = d['gX'], d['F']
    out['prod'] = (-np.minimum(gX, d['gZ']), F)
    gZt = np.where(ov, d['gZ'], d['gZt']); FZt = np.where(ov, F, d['FZt'])
    out['ZT'] = (-np.minimum(gX, gZt), FZt)
    if 'WpZ' in d and 'WtZ' in d:
        pZp, gZp = wdec(d['WpZ'])
        pZt, _ = wdec(d['WtZ'])
        pZm, gZm = wdec(np.minimum(d['WpZ'], d['WtZ']))
        # decision of the combination is one of the two decisions: take that decoder's F
        FZm = np.where(pZm == pZp, F, np.where(pZm == pZt, d['FZt'], np.nan))
        assert not np.isnan(FZm).any()
        out['ZM'] = (-np.minimum(gX, gZm), FZm)
        d['_pZm'], d['_gZm'] = pZm, gZm
    if 'WXh' in d and 'psi' in d and 'WX' in d:
        psi = d['psi']
        pXp, gXp = wdec(d['WX'])
        WXh = np.where(d['ovXh'][:, None].astype(bool), INF, d['WXh'])
        pXh, gXh = wdec(WXh)
        gXh = np.where(d['ovXh'].astype(bool), 0.0, gXh)
        pXm, gXm = wdec(np.minimum(d['WX'], WXh))
        bP = d['obsZ'] ^ wdec(d['WpZ'])[0]
        bM = d['obsZ'] ^ d['_pZm']
        for xn, (px, gx) in (('XH', (pXh, gXh)), ('XM', (pXm, gXm))):
            a = d['obsX'] ^ px
            out[xn] = (-np.minimum(gx, d['gZ']), fid(psi, a, bP))
            out[xn + '+ZM'] = (-np.minimum(gx, d['_gZm']), fid(psi, a, bM))
    return out
def report(d, nt, ys, base='prod'):
    C = cands(d)
    res = {}
    for name, (s, F) in C.items():
        pt = Point(s, 1 - F, nt)
        rows = {Y: pt.at_yield(Y) for Y in ys}
        res[name] = (pt, rows)
        print('%-8s' % name, ' | '.join('Y%.2f %s' % (Y, fmt(rows[Y])) for Y in ys))
    sP, FP = C[base]
    for name in C:
        if name == base: continue
        s, F = C[name]
        row = []
        for Y in ys:
            n = int(np.ceil(Y * nt - 1e-9))
            if n > len(s): continue
            aP = np.zeros(len(s), bool); aP[np.argsort(sP, kind='stable')[:n]] = True
            aC = np.zeros(len(s), bool); aC[np.argsort(s, kind='stable')[:n]] = True
            fP = aP & (1 - FP > 1e-6); fC = aC & (1 - F > 1e-6)
            row.append('Y%.2f chg %d k %d->%d (-%d +%d)' % (Y, (aP != aC).sum() // 2, fP.sum(), fC.sum(), (fP & ~fC).sum(), (fC & ~fP).sum()))
        print('   %-8s' % name, ' | '.join(row))
    return res
if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('patterns', nargs='+'); ap.add_argument('--ys', default='0.3,0.25,0.2,0.15,0.1')
    a = ap.parse_args()
    files = sorted(sum([glob.glob(p) for p in a.patterns], []))
    d, nt = load(files)
    print(len(files), 'files', nt, 'attempts', len(d['F']), 'cat-acc')
    report(d, nt, tuple(float(x) for x in a.ys.split(',')))
