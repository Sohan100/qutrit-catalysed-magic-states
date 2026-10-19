"""Pool hist8 summaries (same design, disjoint chunks) into one summary: sums attempts, aborts, volumes and the
per-bin counts.   python pool8.py <out.json> <summary.json> ..."""
import sys, json
S = [json.load(open(f)) for f in sys.argv[2:]]
out = {k: S[0][k] for k in ('noise', 'D', 'W', 'cap_total')}
out.update(n_chunks=sum(s['n_chunks'] for s in S), chunks=sum((s['chunks'] for s in S), []),
           n_total=sum(s['n_total'] for s in S), n_cprep=sum(s['n_cprep'] for s in S), arms={})
seen = set()
for c in out['chunks']:
    if c in seen:
        sys.exit('duplicate chunk %s' % c)
    seen.add(c)
for name in S[0]['arms']:
    if not all(name in s['arms'] for s in S):
        continue
    acc = {}
    V = VR = 0.0; okV = True
    for s in S:
        a = s['arms'][name]
        for b, n, k, sb in a['bins']:
            e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += sb
        if a['V'] is None or a['VR'] is None:
            okV = False
        else:
            V += a['V']; VR += a['VR']
    out['arms'][name] = dict(n_acc=sum(s['arms'][name]['n_acc'] for s in S), bins=[[b] + acc[b] for b in sorted(acc)],
                             V=V if okV else None, VR=VR if okV else None, logscale=S[0]['arms'][name]['logscale'])
json.dump(out, open(sys.argv[1], 'w'))
print('pooled', out['n_chunks'], 'chunks', out['n_total'], 'attempts', {k: v['n_acc'] for k, v in out['arms'].items()})
