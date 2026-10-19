"""R5C campaign status (laptop sandbox): per stream (block, kind) the queued, running, done and failed job counts and
the mean run time of the done jobs.   python3 status.py [--failed]"""
import glob, json, os, re, sys, collections
J = os.path.expanduser('~/mnt/qcat/jobs')
B = [(0, 99, 'tests'), (100, 9999, '1e-3'), (10000, 19999, '5e-4'), (20000, 29999, '2e-3'), (30000, 39999, '3e-4'), (40000, 49999, '1e-4')]


def key(name):
    m = re.match(r'(\d{10})_(CMP|CULT)_(.+?)(\.result)?\.json$', name)
    if not m:
        return None
    N = int(m.group(1)) - (1800000000 if m.group(2) == 'CMP' else 1900000000)
    rest = m.group(3)
    if m.group(2) == 'CULT':
        return ('cult', re.sub(r'_s\d+$', '', rest))
    blk = next(b for lo, hi, b in B if lo <= N <= hi)
    kind = re.sub(r'_(0\.\d+|1e-\d+)_.*$', '', rest)
    return (blk, kind)


C = collections.defaultdict(lambda: collections.Counter()); T = collections.defaultdict(list); fails = []
for d in ('queue', 'running', 'done', 'failed'):
    for f in os.listdir('%s/%s' % (J, d)):
        nm = f.split('__', 1)[-1]
        if nm.endswith('.result.json'):
            k = key(nm)
            if k and d == 'done':
                try:
                    T[k].append(json.load(open('%s/%s/%s' % (J, d, f)))['seconds'])
                except Exception:
                    pass
            continue
        k = key(nm)
        if k:
            C[k][d] += 1
            if d == 'failed':
                fails.append(nm)
for k in sorted(C, key=lambda k: (['tests', '1e-3', '5e-4', '2e-3', '3e-4', '1e-4', 'cult'].index(k[0]), k[1])):
    c = C[k]; t = T.get(k)
    print('%-5s %-28s queued %4d running %3d done %4d failed %3d %s' % (k[0], k[1], c['queue'], c['running'], c['done'], c['failed'],
          ('mean %.0f s' % (sum(t) / len(t))) if t else ''))
if '--failed' in sys.argv:
    print('\n'.join(fails))
