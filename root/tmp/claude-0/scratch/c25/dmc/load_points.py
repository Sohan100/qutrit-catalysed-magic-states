# Build direct-MC Points from the production shots of every set (no models), as used for the v9 designs:
#   set 1  set1_baseline strict policy (engine 'accepted' = strict accept), c23/set1 run logs + strict aggregate runs
#   set 2a s2qj, set 2b s2k: post/bbpass.py npz (est = 0.75 min(pwX, .5) + min(pwZ, .5), rejected if min weight > 20)
#   set 3a s3a (SI1000), s3as (SD6): t60b npz (est = 0.75 pwX + pwZ)
#   set 3b dev17l / dev18j (SI1000), dev22q / dev22j (SD6): t60t npz (est = 0.75 pwX + pwZ), decode q of the v9 sweep
import numpy as np, glob, json, re, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dmc_lib import Point
S = '@QCAT_ROOT@/root/tmp/claude-0/scratch'
EXTRA = [S + '/c25/prod']          # new top-up runs land here (same file layout as c17/prod)
def eng_shots(f):
    return int(json.load(open(f))['agg']['shots'])
def seeds_of(dirs, name, noise, p, pat):
    out = {}
    for d in dirs:
        for f in glob.glob('%s/%s.%s.%s.s*.%s' % (d, name, noise, p, pat)):
            m = re.search(r'\.s(\d+)\.', os.path.basename(f))
            out.setdefault(m.group(1), []).append(f)
    return out
def v9_q(name, noise, p):
    f = ('%s/c19/sweep/%s_%s.json' % (S, name, p)) if noise == 'SI1000' else ('%s/c22/sweep/%s_SD6_%s.json' % (S, name, p))
    if os.path.exists(f):
        return json.load(open(f)).get('q')
    return None
def pstr(p):
    return '%g' % p
def load_t60(name, noise, p, dirs=None):
    """set 3a / 3b chunks: <tag>.jsonl.q<q>.npz with n_total from <tag>.engine.json"""
    dirs = dirs or ([S + '/c17/prod', S + '/c23/prod'] + EXTRA)
    P = pstr(p)
    files = seeds_of(dirs, name, noise, P, 'jsonl.q*.npz')
    qv = v9_q(name, noise, P)
    est, bad, nt, used = [], [], 0, []
    for seed, fl in sorted(files.items()):
        def qof(f):
            return float(re.search(r'\.jsonl\.q([0-9.e+-]+)\.npz$', f).group(1))
        fl = sorted(fl, key=lambda f: (abs(np.log(qof(f) / qv)) if qv else 0.0, f))
        f = fl[0]
        ej = re.sub(r'\.jsonl\.q[0-9.e+-]+\.npz$', '.engine.json', f)
        if not os.path.exists(ej):
            continue
        z = np.load(f)
        est.append(0.75 * z['pwX'] + z['pwZ']); bad.append(1 - z['F']); nt += eng_shots(ej); used.append(os.path.basename(f))
    if not used:
        return None
    return Point(np.concatenate(est), np.concatenate(bad), nt, dict(files=used))
def load_bb(name, noise, p, W=20, dirs=None):
    dirs = dirs or ([S + '/s2/prod'] + EXTRA)
    P = pstr(p)
    files = seeds_of(dirs, name, noise, P, 'jsonl.bb6.npz')
    est, bad, nt, used = [], [], 0, []
    for seed, fl in sorted(files.items()):
        f = sorted(fl)[0]
        ej = f.replace('.jsonl.bb6.npz', '.engine.json')
        z = np.load(f)
        if 'n_total' in z.files:
            n_here = int(z['n_total'])
        elif os.path.exists(ej):
            n_here = eng_shots(ej)
        else:
            continue
        e = 0.75 * np.minimum(z['pwX'], 0.5) + np.minimum(z['pwZ'], 0.5)
        if W is not None:
            w0X = np.min(z['wX'], axis=1); w0Z = np.min(z['wZ'], axis=1)
            e = np.where((w0X <= W) & (w0Z <= W), e, np.inf)
        est.append(e); bad.append(1 - z['F']); nt += n_here; used.append(os.path.basename(f))
    if not used:
        return None
    return Point(np.concatenate(est), np.concatenate(bad), nt, dict(files=used))
def load_set1(noise, p):
    """strict policy, no decoder: est = 0 for every strict-accepted shot.  Sources: per-shot run logs (c23/set1) and
    aggregate strict runs (engine json with n_F, sum_infid, failure list if any)."""
    P = pstr(p)
    n_tot, n_acc, S_bad, k = 0, 0, 0.0, 0
    used = []
    lg = '%s/c23/set1/run_%s_%s.log' % (S, noise, P)
    if os.path.exists(lg):
        for line in open(lg):
            line = line.strip()
            if line.startswith('{') and '"strict"' in line:
                d = json.loads(line); st = d['strict']
                n_tot += d['shots']; n_acc += st['accepted']
                S_bad += st['infidelity'] * st['accepted'] if st['accepted'] else 0.0
                k += st['logical_errors']['a'] + st['logical_errors']['b']
                used.append(os.path.basename(lg))
    for f in glob.glob('%s/c23/set1/strict_%s_%s*.json' % (S, noise, P)) + glob.glob('%s/c25/prod/set1.%s.%s.s*.engine.json' % (S, noise, P)):
        try:
            a = json.load(open(f))['agg']
        except Exception:
            continue
        n_tot += a['shots']; n_acc += a['counts']['accepted']; S_bad += a['sum_infid']
        fl = f.replace('.engine.json', '.fail.jsonl')
        if os.path.exists(fl):
            k += sum(1 for _ in open(fl))
        else:
            k += int(round(a['sum_infid'] / 0.25)) if a['sum_infid'] > 1e-9 else 0
        used.append(os.path.basename(f))
    if not used:
        return None
    # represent as a Point: k failing shots with mean infidelity, the rest perfect
    bad = np.zeros(n_acc)
    if k:
        bad[:k] = S_bad / k
    return Point(np.zeros(n_acc), bad, n_tot, dict(files=used, strict=True))
DESIGNS = {
    'SI1000': {'1': ('set1', None), '2a': ('bb', 's2qj'), '2b': ('bb', 's2k'), '3a': ('t60', 's3a'),
               '3bL': ('t60', 'dev17l'), '3bJ': ('t60', 'dev18j')},
    'SD6': {'1': ('set1', None), '2a': ('bb', 's2qj'), '2b': ('bb', 's2k'), '3a': ('t60', 's3as'),
            '3bL': ('t60', 'dev22q'), '3bJ': ('t60', 'dev22j')},
}
def load(setname, noise, p):
    kind, name = DESIGNS[noise][setname]
    if kind == 'set1':
        return load_set1(noise, p)
    if kind == 'bb':
        return load_bb(name, noise, p)
    return load_t60(name, noise, p)
