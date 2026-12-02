"""Control groups of a catalyst and their overlap with minimum-weight logicals.

    python3 groups.py show <code> <groups json>        g_X, g_Z of a partition and whether it is valid
    python3 groups.py search <code> <m> [--tries N]    partitions into m balanced groups, smallest (g_X, g_Z) first

g_X = max over groups B and minimum-weight X-logical supports S of |B & S|, g_Z the same for Z. A partition is
valid when no group contains the support of a nontrivial logical (codetools.contains_logical_support, the builder's
own rule). A stuck control on group B applies C on B, whose Pauli expansion has every Pauli on B. With f extra
faults to keep the control's flag silent, the cheapest X-logical component then needs f + 1 + (d_X - g_X) faults.
"""
import itertools, json, os, sys
import numpy as np

BASE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))
sys.path.insert(0, BASE + '/root/home/claude/work/protosim')
sys.path.insert(0, BASE + '/root/home/claude/work/protosim/codes')
from codetools import load_code, contains_logical_support, min_weight_logicals, balanced_sizes  # noqa: E402


def supports(code):
    return {t: [frozenset(s) for s in min_weight_logicals(code, t)['supports']] for t in 'XZ'}


def overlap(groups, S):
    return max(len(set(g) & s) for g in groups for s in S)


def show(code, groups):
    S = supports(code)
    ok = not any(contains_logical_support(code, g) for g in groups)
    return dict(valid=ok, gX=overlap(groups, S['X']), gZ=overlap(groups, S['Z']), nX=len(S['X']), nZ=len(S['Z']))


def search(code, m, tries=200000, seed=1):
    n = int(code['n'])
    S = supports(code)
    sizes = balanced_sizes(n, m)
    rng = np.random.default_rng(seed)
    best = {}
    exhaustive = m == 3 and n <= 15
    if exhaustive:
        cands = []
        pos = list(range(n))
        a = sizes[0]
        for g1 in itertools.combinations(pos, a):
            if g1[0] != 0:
                continue
            rest = [x for x in pos if x not in g1]
            for g2 in itertools.combinations(rest, sizes[1]):
                if g2[0] != rest[0]:
                    continue
                g3 = [x for x in rest if x not in g2]
                cands.append([list(g1), list(g2), g3])
        it = cands
    else:
        def gen():
            for _ in range(tries):
                perm = list(rng.permutation(n)); s = 0; gs = []
                for sz in sizes:
                    gs.append(sorted(int(x) for x in perm[s:s + sz])); s += sz
                yield gs
        it = gen()
    for gs in it:
        key = (overlap(gs, S['X']), overlap(gs, S['Z']))
        if key in best:
            continue
        if any(contains_logical_support(code, g) for g in gs):
            continue
        best[key] = gs
    return sorted(best.items()), exhaustive


if __name__ == '__main__':
    code = load_code(sys.argv[2])
    if sys.argv[1] == 'show':
        print(json.dumps(show(code, json.loads(sys.argv[3]))))
    else:
        a = sys.argv[4:]
        tries = int(a[a.index('--tries') + 1]) if '--tries' in a else 200000
        res, ex = search(code, int(sys.argv[3]), tries)
        print('%s m=%s (%s): %d distinct (gX, gZ) among valid partitions' % (sys.argv[2], sys.argv[3],
              'exhaustive' if ex else 'random %d' % tries, len(res)))
        for k, gs in res:
            print('  gX=%d gZ=%d  %s' % (k[0], k[1], json.dumps(gs)))
