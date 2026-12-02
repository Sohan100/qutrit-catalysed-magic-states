"""Score the q values of one (family, p) on its training chunks and pick q by the rule in swplan.py.
    python3 qtune.py <family> <p> [q,q,...]       (default: the swplan grid plus any extra q folders already run)
Reads data/ORCH/cc/sweep/hist/train/<family>_<p>_q<q>_SF0c53.json (swboard.sh). Writes qtune/<family>_<p>.json and
prints one row per q. Cuts, P and P90 as R8C_confirm/code/score8c.py: tie-safe cuts at bin edges, P the mean
infidelity of the kept states, P90 from the failure count (1 - F > 1e-6) with dmc_lib.ul."""
import glob, json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
BASE = os.path.abspath(os.path.join(HERE, '..', '..', '..', '..'))
sys.path.insert(0, HERE)
sys.path.insert(0, BASE + '/root/tmp/claude-0/scratch/c25/dmc')
from dmc_lib import ul  # noqa: E402
import swplan as S  # noqa: E402
ARM = 'grow:ZM+C'


def curve(f):
    s = json.load(open(f)); acc = {}
    for b, n, k, sb in s['arms'][ARM]['bins']:
        e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += sb
    bins = sorted(acc)
    n = np.array([acc[b][0] for b in bins], float); k = np.array([acc[b][1] for b in bins], float)
    sb = np.array([acc[b][2] for b in bins], float)
    N, K = np.cumsum(n), np.cumsum(k)
    return s['n_total'], N, K, np.cumsum(sb) / N


def score(f, T):
    nt, N, K, P = curve(f)
    ok = np.flatnonzero(P <= T)
    if not len(ok):
        return dict(Y=0.0, k=0, n=0, P=None, P90=None, nt=int(nt), Ymax=float(N[-1] / nt))
    j = ok[-1]
    return dict(Y=float(N[j] / nt), k=int(K[j]), n=int(N[j]), P=float(P[j]), P90=float(ul(K[j]) / N[j]), nt=int(nt),
                Ymax=float(N[-1] / nt))


def main():
    fam, p = sys.argv[1], sys.argv[2]
    H = HERE + '/hist/train'
    if len(sys.argv) > 3:
        qs = sys.argv[3].split(',')
    else:
        qs = sorted(set(S.q_grid(fam, p)) | set(os.path.basename(g)[len(fam) + len(p) + 3:-len('_SF0c53.json')]
                    for g in glob.glob('%s/%s_%s_q*_SF0c53.json' % (H, fam, p))), key=float)
    T = S.target(p); q0 = S.qstr(S.q0(fam, p))
    rows = {}
    for q in qs:
        f = '%s/%s_%s_q%s_SF0c53.json' % (H, fam, p, q)
        if os.path.exists(f):
            rows[q] = score(f, T)
    if q0 not in rows:
        sys.exit('no training hist for q0 = %s' % q0)
    best = max(rows, key=lambda q: (rows[q]['Y'], -abs(np.log(float(q) / float(q0)))))
    decided = rows[best]['k'] >= S.MIN_K and rows[best]['Y'] > 0
    pick = best if decided else q0
    lo, hi = min(rows, key=float), max(rows, key=float)
    edge = decided and best in (lo, hi)
    print('%s p=%s  T=%.3g  q0=%s  training attempts %d' % (fam, p, T, q0, rows[q0]['nt']))
    for q in sorted(rows, key=float):
        r = rows[q]
        print('   q %-9s Y %.4f (k%d, P %s, P90 %s) Ymax %.4f%s' % (
            q, r['Y'], r['k'], '%.2e' % r['P'] if r['P'] is not None else '-', '%.1e' % r['P90'] if r['P90'] else '-',
            r['Ymax'], '  <- pick' if q == pick else ''))
    why = ('winner at the grid edge, extend' if edge else 'decided') if decided else \
        'undecided (fewer than %d failures at the winning cut), keep q0' % S.MIN_K
    print('   pick q %s: %s' % (pick, why))
    os.makedirs(HERE + '/qtune', exist_ok=True)
    json.dump(dict(family=fam, p=p, T=T, q0=q0, rows=rows, best=best, decided=decided, edge=edge, pick=pick),
              open('%s/qtune/%s_%s.json' % (HERE, fam, p), 'w'), indent=1)


if __name__ == '__main__':
    main()
