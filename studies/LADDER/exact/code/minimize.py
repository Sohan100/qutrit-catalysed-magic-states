"""LADDER exact: minimal failing fault sets from production failures (greedy deletion with engine + production decoder).

    python3 minimize.py <pir> <q> <f1 json> <mine json> <out json> [gmin] [per]

For each mined failure with score >= gmin, repeatedly try to delete one fault; a deletion is kept when the remaining
list, run through the engine (multi mode, `per` seeds) and the production acceptance and decoder, is still accepted
and failing (1 - F > 1e-6) in at least one seed. Reports the minimal lists with acceptance-and-failure fraction,
1 - F values and scores.
"""
import json, os, subprocess, sys, collections
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dec import Dec  # noqa: E402
from pirmap import PirMap, ARITY2  # noqa: E402

B = '@QCAT_ROOT@'
ENG = B + '/studies/LADDER/exact/engine/protosim_x'


def fline(M, f):
    loc = f[0]
    n = 4 if M.locs[loc]['op'] in ARITY2 else 2
    return '@%d %s' % (loc, ' '.join(str(x) for x in f[1:1 + n]))


def evaluate(pir, D, M, lists, per, tag, seed=7):
    """lists: list of fault lists ([loc, p0..p3]). Returns per list: (n accepted&failing, n, 1-F values, g values)."""
    lp = tag + '.lists'
    with open(lp, 'w') as fh:
        for i, L in enumerate(lists):
            if i:
                fh.write('%\n')
            fh.write('\n'.join(fline(M, f) for f in L) + '\n' if L else '# empty\n')
    op = tag + '.jsonl'
    subprocess.check_call([ENG, pir, 'multi', 'lists=' + lp, 'per=%d' % per, 'seed=%d' % seed, 'out=' + op],
                          stdout=subprocess.DEVNULL)
    rows = [json.loads(l) for l in open(op)]
    keep, r = D.run(rows)
    res = [[0, 0, [], []] for _ in lists]
    for d in keep:
        res[d['j']][1] += 1
    for i, si in enumerate(r['sel']):
        if 1 - r['F'][i] > 1e-6:
            j = keep[si]['j']
            res[j][0] += 1
            res[j][2].append(round(float(1 - r['F'][i]), 4))
            res[j][3].append(round(float(r['g'][i]), 1))
    os.remove(lp)
    os.remove(op)
    return res


if __name__ == '__main__':
    pir, q, f1, minep, outp = sys.argv[1:6]
    gmin = float(sys.argv[6]) if len(sys.argv) > 6 else 30.0
    per = int(sys.argv[7]) if len(sys.argv) > 7 else 64
    M = PirMap(pir)
    D = Dec(pir, float(q), f1)
    R = [r for r in json.load(open(minep)) if r['g'] >= gmin]
    cur = [list(map(list, r['fl'])) for r in R]
    tag = outp + '.tmp'
    # confirm the full lists fail
    base = evaluate(pir, D, M, cur, per, tag)
    active = [i for i in range(len(R)) if base[i][0] > 0]
    print('targets', len(R), 'reproduced', len(active), flush=True)
    changed = True
    while changed:
        changed = False
        cand, who = [], []
        for i in active:
            if len(cur[i]) <= 1:
                continue
            for k in range(len(cur[i])):
                cand.append(cur[i][:k] + cur[i][k + 1:])
                who.append((i, k))
        if not cand:
            break
        res = evaluate(pir, D, M, cand, per, tag)
        done = set()
        for (i, k), rr in zip(who, res):
            if i in done or rr[0] == 0:
                continue
            cur[i] = cur[i][:k] + cur[i][k + 1:]
            done.add(i)
            changed = True
        print('round: reduced', len(done), 'sizes', collections.Counter(len(cur[i]) for i in active), flush=True)
    final = evaluate(pir, D, M, [cur[i] for i in active], 4 * per, tag)
    out = []
    for i, rr in zip(active, final):
        r = R[i]
        out.append(dict(seed=r['seed'], s=r['s'], prod_F=r['F'], prod_g=r['g'], nf=r['nf'], minimal=cur[i],
                        lines=[fline(M, f) for f in cur[i]],
                        where=[[M.locs[f[0]]['op'], M.locs[f[0]]['tick'], list(M.locs[f[0]]['q'])] for f in cur[i]],
                        accfail=rr[0], n=rr[1], infid=sorted(set(rr[2])), g=sorted(set(rr[3]))))
    json.dump(out, open(outp, 'w'), indent=1)
    print('minimal sizes', collections.Counter(len(o['minimal']) for o in out))
