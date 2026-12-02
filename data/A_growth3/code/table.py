"""Report table: P at Y = 0.3, 0.2, 0.1 (with 90% Poisson limits) and Y at P = 1e-5, 1e-6 (point estimate: the largest
yield whose counted-failure P is at or below the target) for each candidate."""
import numpy as np, glob, sys, os, json, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, next(p for p in ('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/dmc', os.path.expandvars('$HOME/mnt/qcat/root/tmp/claude-0/scratch/c25/dmc')) if os.path.isdir(p)))
from dmc_lib import Point, fmt
import anam
def y_at_p(pt, target):
    # cumulative P(n) = cs[n] / n; largest n with P <= target (n >= 1)
    n = np.arange(1, len(pt.est) + 1)
    P = pt.cs[1:] / n
    ok = np.flatnonzero(P <= target)
    if not len(ok):
        return None
    nmax = ok[-1] + 1
    return dict(Y=nmax / pt.n_total, n=int(nmax), k=int(pt.ck[nmax]))
if __name__ == '__main__':
    ap = argparse.ArgumentParser(); ap.add_argument('patterns', nargs='+'); ap.add_argument('--names', default=None)
    ap.add_argument('--json', default=None)
    a = ap.parse_args()
    files = sorted(sum([glob.glob(p) for p in a.patterns], []))
    d, nt = anam.load(files)
    C = anam.cands(d)
    names = a.names.split(',') if a.names else list(C)
    out = {}
    print('%d files, N_total %d, catalyst-accepted %d' % (len(files), nt, len(d['F'])))
    for name in names:
        s, F = C[name]
        pt = Point(s, 1 - F, nt)
        row = {}
        cells = []
        for Y in (0.3, 0.2, 0.15, 0.1):
            r = pt.at_yield(Y)
            row['P@%.2f' % Y] = r
            cells.append('-' if r is None else ('%.2g (k%d, <%.2g)' % (r['P'], r['k'], r['P_hi'])))
        for tgt in (1e-5, 1e-6):
            r = y_at_p(pt, tgt)
            row['Y@%g' % tgt] = r
            cells.append('-' if r is None else '%.3f (k%d)' % (r['Y'], r['k']))
        out[name] = row
        print('%-8s | %s' % (name, ' | '.join(cells)))
    if a.json:
        json.dump(dict(files=files, n_total=nt, rows=out), open(a.json, 'w'), indent=1, default=float)
