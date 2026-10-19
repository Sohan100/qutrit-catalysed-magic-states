"""Slim a hist8 summary for moving it between laptop and cloud: keep the given arms (default grow:ZM+C), round the
sums of 1 - F to 4 significant digits, print gzip + base64 (or, with -d, decode stdin into the given file).
    python slim8.py <summary.json> [arms]        python slim8.py -d <out.json> < b64"""
import sys, json, gzip, base64
if sys.argv[1] == '-d':
    open(sys.argv[2], 'wb').write(gzip.decompress(base64.b64decode(sys.stdin.read().strip())))
    sys.exit()
s = json.load(open(sys.argv[1]))
keep = (sys.argv[2] if len(sys.argv) > 2 else 'grow:ZM+C').split(',')
s['arms'] = {k: v for k, v in s['arms'].items() if k in keep}
import os
thr = float(os.environ.get('SLIM_COARSE', '-20'))
for v in s['arms'].values():
    if not v.get('logscale'):
        # growth arms (score in dB): above thr dB (estimates above about 1e-2, far past every P cut) merge into 1 dB bins
        acc = {}
        for b, n, k, x in v['bins']:
            if b * s['W'] > thr:
                b = int(round(int(b * s['W']) / s['W']))
            e = acc.setdefault(b, [0, 0, 0.0]); e[0] += n; e[1] += k; e[2] += x
        v['bins'] = [[b] + acc[b] for b in sorted(acc)]
    v['bins'] = [[b, n, k, float('%.4g' % x)] for b, n, k, x in v['bins']]
s['chunks'] = [c.split('.s')[-1] for c in s['chunks']]
print(base64.b64encode(gzip.compress(json.dumps(s, separators=(',', ':')).encode(), 9)).decode())
