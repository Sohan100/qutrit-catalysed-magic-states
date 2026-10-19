"""Slim a cult_hist summary for transfer: bins coarsened to 0.1 dB (a bin's failures count once any shot of it is kept),
fails list replaced by its length, sums of 1 - F to 4 significant digits; prints gzip + base64.  -d decodes stdin.
    python cult_slim.py <summary.json>        python cult_slim.py -d <out.json> < b64"""
import sys, json, gzip, base64, math
if sys.argv[1] == '-d':
    open(sys.argv[2], 'wb').write(gzip.decompress(base64.b64decode(sys.stdin.read().strip()))); sys.exit()
s = json.load(open(sys.argv[1]))
W0, W1 = s['W'], 0.1
acc = {}
for b, n, k, sb in s['bins']:
    c = int(math.floor(b * W0 / W1 + 1e-9))
    e = acc.setdefault(c, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += sb
s['W'] = W1
s['bins'] = [[c, e[0], e[1], float('%.4g' % e[2])] for c, e in sorted(acc.items())]
s['n_fails'] = len(s.pop('fails'))
print(base64.b64encode(gzip.compress(json.dumps(s, separators=(',', ':')).encode(), 9)).decode())
