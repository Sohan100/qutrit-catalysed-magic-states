"""Compare pooled points files (stack points.py output) of a baseline and candidates.
    python compare7.py <base.json> <cand.json> [<cand2.json> ...] [--arms pass:C,grow:ZM+C]
Prints per arm: attempts, Ymax, Y@P (1e-5, 3e-6, 1e-6) with k, qr/state at those cuts, P@Y with k, and the unpaired
conditional binomial test at Y = 0.35 ... 0.10 (k_cand | k_base + k_cand ~ Bin(k_tot, n_cand / (n_base + n_cand)))."""
import json, sys
from scipy.stats import binomtest
args = [a for a in sys.argv[1:] if not a.startswith('--')]
arms = None
for a in sys.argv[1:]:
    if a.startswith('--arms'):
        arms = a.split('=', 1)[1].split(',')
files = args
data = [json.load(open(f)) for f in files]
def get_arm(d, a):
    return d.get('arms', {}).get(a)
def yap(arm, t):
    for e in arm.get('y_at_p', []):
        if abs(e['target'] - t) < 1e-12:
            return e
    return None
def pt(arm, Y):
    for e in arm.get('points', []):
        if abs(e['Y'] - Y) < 1e-9 and 'at' not in e:
            return e
    return None
arms = arms or sorted(set(k for d in data for k in d.get('arms', {})))
for a in arms:
    print('== arm', a)
    for f, d in zip(files, data):
        arm = get_arm(d, a)
        if not arm:
            print('  %-40s (missing)' % f.split('/')[-1]); continue
        cells = []
        for t in (1e-5, 3e-6, 1e-6):
            e = yap(arm, t)
            cells.append('%.4f(k%d,qr%s)' % (e['Y'], e['k'], ('%.0f' % e['qr']) if e.get('qr') else '-') if e else '-')
        print('  %-40s N %.3gM Ymax %.4f k_all %d | Y@1e-5 %s | Y@3e-6 %s | Y@1e-6 %s' % (
            f.split('/')[-1], arm['n_total'] / 1e6, arm['Ymax'], arm['k_all'], cells[0], cells[1], cells[2]))
    base = get_arm(data[0], a)
    if not base:
        continue
    for f, d in zip(files[1:], data[1:]):
        arm = get_arm(d, a)
        if not arm:
            continue
        out = []
        for Y in (0.35, 0.3, 0.25, 0.2, 0.15, 0.1):
            b, c = pt(base, Y), pt(arm, Y)
            if not b or not c:
                continue
            kt = b['k'] + c['k']
            pv = binomtest(c['k'], kt, c['n'] / (b['n'] + c['n'])).pvalue if kt else 1.0
            out.append('Y%.2f %d/%d vs %d/%d p=%.2g' % (Y, b['k'], b['n'], c['k'], c['n'], pv))
        print('   test %s vs base: %s' % (f.split('/')[-1], ' | '.join(out)))
