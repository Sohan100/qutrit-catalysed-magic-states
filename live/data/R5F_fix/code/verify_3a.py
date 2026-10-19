"""R5F: check r5f3a's pooled growth and D arms on single chunks against the job's own gpoints / dpoints files
(R5G's g3a_points.py and d_points.py on the same chunk).   python3 verify_3a.py <stem> [<stem> ...]"""
import glob, json, os, re, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import harvest as H  # noqa: E402  (binds r5f3a)
R3A = H.R3A
GMAP = {'P:PROD': 'P:PROD', 'G:prod': 'G:prod', 'G:prod+A3': 'G:prod+A3', 'G:ZM': 'G:ZM', 'G:ZM+A3': 'G:ZM+A3',
        'P:CAND+A3': 'P:CAND+A3', 'G:J+CAND': 'G:J+CAND', 'G:ZM+CAND': 'G:ZM+CAND', 'G:ZM+CAND+A3': 'G:ZM+CAND+A3',
        'P:P5X+A3': 'P:P5X+A3', 'G:ZM+P5X': 'G:ZM+P5X', 'G:ZM+P5X+A3': 'G:ZM+P5X+A3'}
def cmp(mine, ref, label):
    bad = 0
    for k, a in mine.items():
        r = ref.get(k)
        if r is None:
            print('  %-14s missing in the job file' % k); bad += 1; continue
        y5m = [q for q in a['y_at_p'] if q['target'] == 1e-5]
        y5r = r['y_at_p'].get('1e-05')
        same = (a['n_acc'] == r['n_acc'] and a['k_all'] == r['k_all'] and abs(a['n_total'] - r['nt']) < 1e-6
                and ((not y5m and not y5r) or (y5m and y5r and y5m[0]['n'] == y5r['n'] and y5m[0]['k'] == y5r['k'])))
        bad += not same
        print('  %-14s %s  n_acc %d/%d  k_all %d/%d  Y@1e-5 %s/%s' % (k, 'same' if same else 'DIFFERS', a['n_acc'], r['n_acc'],
              a['k_all'], r['k_all'], ('%.4f k%d' % (y5m[0]['Y'], y5m[0]['k'])) if y5m else '-',
              ('%.4f k%d' % (y5r['Y'], y5r['k'])) if y5r else '-'))
    print('  %s: %d arms, %d differ' % (label, len(mine), bad))
for st in sys.argv[1:]:
    d, b = os.path.dirname(st), os.path.basename(st)
    seed = re.search(r'\.s(\d+)$', st).group(1)
    print(b)
    gp = glob.glob('%s/gpoints_*_s%s.json' % (d, seed))
    if gp:
        g = R3A.g3a_pool([st], {st})
        cmp(g['arms'], json.load(open(gp[0]))['arms'], 'growth vs ' + os.path.basename(gp[0]))
    dp = glob.glob('%s/dpoints_*_s%s.json' % (d, seed))
    if dp:
        r = R3A.d_pool([st])
        cmp(r['arms'], json.load(open(dp[0]))['arms'], 'D vs ' + os.path.basename(dp[0]))
        print('  calib', {k: v for k, v in r['calib'].items()})
