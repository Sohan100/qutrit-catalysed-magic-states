"""LADDER exact: minimal failing fault sets of replayed production failures (six.py output).

Greedy deletion with the private engine (multi mode) and the production acceptance and decoder, in two modes:
  any:   a deletion is kept if the rest is accepted and fails in at least one of `per` seeds
  score: a deletion is kept if the rest is accepted and fails with score >= the point's cut in at least one seed
The final sets are evaluated with `per_final` seeds. Engine seeds are taken from a counter (seed0, seed0+1, ...) and
listed in the output so that they can be recorded in studies/LADDER/seeds.txt.

    python3 six_min.py <six json> <out json> <seed0> [per] [per_final]
"""
import collections, json, math, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pirmap import PirMap  # noqa: E402
from minimize import evaluate, fline  # noqa: E402
from dec import Dec  # noqa: E402

inp, outp, seed0 = sys.argv[1], sys.argv[2], int(sys.argv[3])
per = int(sys.argv[4]) if len(sys.argv) > 4 else 128
per_final = int(sys.argv[5]) if len(sys.argv) > 5 else 1024
R = json.load(open(inp))
seeds = []
cur = [seed0]


def nxt(purpose):
    s = cur[0]
    cur[0] += 1
    seeds.append([s, purpose])
    return s


out = []
for e in R:
    pir, q, f1, p = e['pir'], e['q'], e['f1'], float(e['p'])
    cut = 2 * 10 * math.log10(1 / p)
    M = PirMap(pir)
    D = Dec(pir, q, f1)
    tag = outp + '.tmp'
    full = [list(f) for f in e['fl']]
    res = dict(p=e['p'], chunk_seed=e['seed'], shot=e['s'], prod_F=e['F'], prod_g=e['g'], nf=e['nf'], cut_u2_dB=cut,
               full=[fline(M, f) for f in full])
    for mode in ('any', 'score'):
        curset = list(full)
        changed = True
        while changed and len(curset) > 1:
            changed = False
            cand = [curset[:k] + curset[k + 1:] for k in range(len(curset))]
            rr = evaluate(pir, D, M, cand, per, tag, seed=nxt('six_min %s p=%s shot %d deletion round, %d lists x %d' %
                                                               (mode, e['p'], e['s'], len(cand), per)))
            for k, r in enumerate(rr):
                ok = r[0] > 0 if mode == 'any' else any(g >= cut for g in r[3])
                if ok:
                    curset = cand[k]
                    changed = True
                    break
        fin = evaluate(pir, D, M, [curset], per_final, tag, seed=nxt('six_min final p=%s shot %d %s, %d seeds' %
                                                                       (e['p'], e['s'], mode, per_final)))[0]
        # outcome histogram: (1-F, score) -> fraction of seeds
        hist = collections.Counter(zip(fin[2], fin[3]))
        res[mode] = dict(faults=[fline(M, f) for f in curset],
                         where=[[M.locs[f[0]]['op'], M.locs[f[0]]['tick'], list(M.locs[f[0]]['q']),
                                 list(f[1:5])] for f in curset],
                         weight=len(curset), rf=[M.rf(f[0]) for f in curset],
                         accfail=fin[0] / per_final, accfail_ge_cut=sum(c for (a, g), c in hist.items() if g >= cut) / per_final,
                         outcomes=sorted([[a, g, c / per_final] for (a, g), c in hist.items()], key=lambda x: -x[2])[:8])
        print('p', e['p'], 'shot', e['s'], mode, 'weight', len(curset), 'accfail', res[mode]['accfail'],
              'at>=cut', res[mode]['accfail_ge_cut'], res[mode]['outcomes'][:3], flush=True)
        for w in res[mode]['where']:
            print('      ', w, flush=True)
    out.append(res)
json.dump(dict(results=out, seeds=seeds), open(outp, 'w'), indent=1)
print('seeds used', seeds[0][0], 'to', seeds[-1][0])
