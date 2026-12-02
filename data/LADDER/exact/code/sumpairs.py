"""LADDER exact: summary of failing pairs (pairs_py json and/or pairs_eng json): A per tag, by score band, by 1-F, and
examples with fault descriptions.

    python3 sumpairs.py <singles.idx.json> <p> [--py file] [--eng file] [--out json]
"""
import collections, json, sys

idx = json.load(open(sys.argv[1]))
p = float(sys.argv[2])
a = sys.argv[3:]
py = a[a.index('--py') + 1] if '--py' in a else None
eng = a[a.index('--eng') + 1] if '--eng' in a else None
outp = a[a.index('--out') + 1] if '--out' in a else None


def desc(j):
    e = idx[j]
    return '%s t%d q%s P%s' % (e[6], e[7], e[8], e[1:5])


rows = []
if py:
    for f in json.load(open(py))['fails']:
        g = f.get('g')
        if g is None:
            g = min(x for x in (f.get('gX'), f.get('gZ')) if x is not None)
        rows.append(dict(src='py', tag=f['tag'], W=f['W'], infid=(1 - f['F']) if f.get('F') is not None else None,
                         g=g, ex=[f['m1'][:1], f['m2'][:1]]))
if eng:
    for r in json.load(open(eng))['results']:
        if r['accfail'] <= 0:
            continue
        for infid, g, frac in r['outcomes']:
            rows.append(dict(src='eng', tag='engine', W=r['rf'] * frac, infid=infid, g=g, ex=[[r['set'][0]], [r['set'][1]]]))
out = {}
tot = sum(r['W'] for r in rows)
out['A_total'] = tot / p ** 2
out['A_infid'] = sum(r['W'] * (r['infid'] or 0) for r in rows) / p ** 2
bands = [(0, 15), (15, 30), (30, 45), (45, 60), (60, 75), (75, 85), (85, 1e9)]
out['A_by_score_dB'] = {'%g-%g' % b: sum(r['W'] for r in rows if b[0] <= r['g'] < b[1]) / p ** 2 for b in bands}
out['A_by_tag'] = {t: sum(r['W'] for r in rows if r['tag'] == t) / p ** 2 for t in set(r['tag'] for r in rows)}
out['A_by_infid'] = {str(k): sum(r['W'] for r in rows if r['infid'] is not None and round(r['infid'], 3) == k) / p ** 2
                     for k in sorted(set(round(r['infid'], 3) for r in rows if r['infid'] is not None))}
out['max_score_dB'] = max((r['g'] for r in rows), default=None)
top = sorted(rows, key=lambda r: -r['g'])[:12]
out['highest_score_examples'] = [dict(g=r['g'], infid=r['infid'], W_over_p2=r['W'] / p ** 2, tag=r['tag'],
                                      f1=desc(r['ex'][0][0]) if r['ex'][0] and r['ex'][0][0] is not None else None,
                                      f2=desc(r['ex'][1][0]) if r['ex'][1] and r['ex'][1][0] is not None else None)
                                 for r in top]
big = sorted(rows, key=lambda r: -r['W'])[:12]
out['largest_weight_examples'] = [dict(g=r['g'], infid=r['infid'], W_over_p2=r['W'] / p ** 2, tag=r['tag'],
                                       f1=desc(r['ex'][0][0]) if r['ex'][0] and r['ex'][0][0] is not None else None,
                                       f2=desc(r['ex'][1][0]) if r['ex'][1] and r['ex'][1][0] is not None else None)
                                  for r in big]
print(json.dumps(out, indent=1))
if outp:
    json.dump(out, open(outp, 'w'), indent=1)
