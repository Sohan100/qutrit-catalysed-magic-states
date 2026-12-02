"""local analysis of the o7c33 SD6 results: A with errors by score band, examples."""
import json, math, collections, sys, os
R = sys.argv[1]
p = 1e-3
idx = json.load(open(os.path.join(R, 'singles.idx.json')))


def desc(j):
    e = idx[j]
    return '%s t%d %s P%s' % (e[6], e[7], e[8], ''.join(map(str, e[1:5])))


BANDS = [(0, 15), (15, 30), (30, 45), (45, 60), (60, 85), (85, 1e9)]


def band(g):
    for a, b in BANDS:
        if a <= g < b:
            return '%g-%g' % (a, b) if b < 1e9 else '>=85'


def sampled(name, k):
    d = json.load(open(os.path.join(R, name + '.eng.json')))
    NS, W = d['sampled'], d['W_all']
    pk = p ** k
    vals = [0.0] * NS
    byb = collections.defaultdict(list)
    byf = collections.defaultdict(float)
    res = d['results']
    for i, x in enumerate(res):
        vals[i] = x['accfail']
        for a, g, fr in x['outcomes']:
            byb[band(g)].append(fr)
            byf[a] += fr
    m = sum(vals) / NS
    var = sum(v * v for v in vals) / NS - m * m
    se = math.sqrt(max(var, 0) / NS)
    out = dict(sampled=NS, W_all_over_pk=W / pk, A=W * m / pk, A_se=W * se / pk,
               by_score={b: W * sum(v) / NS / pk for b, v in byb.items()},
               by_infid={str(a): W * v / NS / pk for a, v in byf.items()},
               A_infid=W * sum(a * v for a, v in byf.items()) / NS / pk,
               max_score=max((o[1] for x in res for o in x['outcomes']), default=None))
    hi = [x for x in res if any(o[1] >= 85 for o in x['outcomes'])]
    out['examples_hi'] = [dict(set=[desc(j) for j in x['set']], accfail=x['accfail'], outcomes=x['outcomes'][:3]) for x in hi[:6]]
    top = sorted(res, key=lambda x: -max((o[1] for o in x['outcomes']), default=0))[:5]
    out['examples_top_score'] = [dict(set=[desc(j) for j in x['set']], accfail=x['accfail'], outcomes=x['outcomes'][:3]) for x in top]
    big = sorted(res, key=lambda x: -x['rf'] * x['accfail'])[:5]
    out['examples_big'] = [dict(set=[desc(j) for j in x['set']], rf_over_pk=x['rf'] / pk, accfail=x['accfail'],
                                outcomes=x['outcomes'][:3]) for x in big]
    return out


res = {}
res['pairs_engine_sampled'] = sampled('engs', 2)
res['class1_sampled'] = sampled('xls', 3)
res['class2_sampled'] = sampled('c2ts', 3)
py = json.load(open(os.path.join(R, 'py.sum.json')))
res['pairs_python'] = {k: py[k] for k in ('A_total', 'A_infid', 'A_by_score_dB', 'A_by_tag', 'A_by_infid', 'max_score_dB')}
s = json.load(open(os.path.join(R, 's2cat.strat.json')))
gs = [f['g'] for f in s['fail_list']]
half = [f for f in s['fail_list'] if abs(1 - f['F'] - 0.5) < 1e-6]
res['strat_k2_catalyst_side'] = {k: s[k] for k in ('k', 'shots', 'nloc', 'e_k_over_pk', 'accepted', 'fails', 'A_L',
                                                    'A_L_poisson95', 'infid_weighted_A_L', 'fails_g_ge_cut')}
res['strat_k2_catalyst_side']['max_score'] = max(gs)
res['strat_k2_catalyst_side']['score_hist_10dB'] = sorted(collections.Counter(int(g // 10) * 10 for g in gs).items())
key = {(e[0], tuple(e[1:5])): j for j, e in enumerate(idx)}
res['strat_k2_catalyst_side']['F_half_examples'] = [dict(g=f['g'], faults=[desc(key[(l[0], tuple(l[1:5]))]) for l in f['fl']])
                                                    for f in half]
json.dump(res, open(os.path.join(R, 'analysis.json'), 'w'), indent=1)
print(json.dumps(res, indent=1)[:9000])
