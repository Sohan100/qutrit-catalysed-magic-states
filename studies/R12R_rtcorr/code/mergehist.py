"""R12R2: merge hist summaries (same arms, bin width) into one file.   python3 mergehist.py <out.json> <in.json> ..."""
import sys, json
out = sys.argv[1]; H = [json.load(open(f)) for f in sys.argv[2:]]
M = dict(noise=H[0]['noise'], D=H[0].get('D'), W=H[0]['W'], n_chunks=sum(h.get('n_chunks', 1) for h in H),
         n_total=sum(h['n_total'] for h in H), n_cprep=sum(h.get('n_cprep', 0) for h in H), arms={})
for a in H[0]['arms']:
    if not all(a in h['arms'] for h in H):
        continue
    acc = {}
    for h in H:
        for b, n, k, s in h['arms'][a]['bins']:
            e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += s
    M['arms'][a] = dict(n_acc=sum(v[0] for v in acc.values()), bins=[[b, v[0], v[1], v[2]] for b, v in sorted(acc.items())],
                        V=sum(h['arms'][a]['V'] for h in H), VR=sum(h['arms'][a].get('VR', h['arms'][a]['V']) for h in H),
                        logscale=H[0]['arms'][a].get('logscale', False))
json.dump(M, open(out, 'w'))
print('merged', len(H), 'files', M['n_total'], 'attempts')
