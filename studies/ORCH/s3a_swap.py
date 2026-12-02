"""Orchestrator, 2026-10-10 15:00 PDT: swap the queued set-3a campaign jobs to R5G's adopted stack.
s3a -> s3arx circuit with P5X, Gf growth (40 dB filter) and the D arm at 1e-3 and 5e-4. s3as -> rx with Gf growth.
Old job files go to studies/ORCH/hold_s3a_r4 (moved.json lists them). Adds decode-only Gf growth jobs for finished chunks."""
import glob, json, os, re, subprocess, sys
H = os.path.expanduser('~/mnt/qcat'); J = H + '/jobs'; Q = J + '/queue'
ORCH = H + '/studies/ORCH'; HOLD = ORCH + '/hold_s3a_r4'
os.makedirs(HOLD, exist_ok=True)
MK = H + '/studies/R5G_set3a/code/mkstack_r5g.py'
DRY = '--dry' in sys.argv
pat = re.compile(r'(\d{10})_CMP_(test_)?(s3a|s3as)_([0-9.e-]+)_s(\d+)\.json$')
moved = []
for f in sorted(glob.glob(Q + '/18*_CMP_*.json')):
    b = os.path.basename(f); m = pat.match(b)
    if not m:
        continue
    j = json.load(open(f))
    eng = [s for s in j['steps'] if s[0] == 'protosim'][0]
    shots = int([a for a in eng if a.startswith('shots=')][0][6:])
    rec = dict(name=b[:-5], N=int(m.group(1)) - 1800000000, test=bool(m.group(2)), d=m.group(3), p=m.group(4),
               seed=int(m.group(5)), shots=shots, out=j['steps'][0][2])
    if not DRY:
        try:
            os.replace(f, HOLD + '/' + b)
        except OSError:
            continue                      # claimed by the worker meanwhile
    moved.append(rec)
if not DRY:
    json.dump(moved, open(HOLD + '/moved.json', 'w'), indent=1)
print('moved', len(moved), 'tests', sum(m['test'] for m in moved))
OPTS = {'s3a': ['--bare', '--opt', 'P5X', '--opt', 'rx', '--opt', 'Gf'], 's3as': ['--bare', '--opt', 'rx', '--opt', 'Gf']}
def mk(d, p, seed, shots, out, name, extra=(), queue=True):
    cmd = ['python3', MK, d, p, str(seed), str(shots), out, *OPTS[d], *extra] + (['--queue', Q, '--name', name] if queue else ['--name', name])
    if DRY and queue:
        return None
    r = subprocess.run(cmd, check=True, capture_output=True, text=True)
    return None if queue else json.loads(r.stdout)
made = []
for m in moved:
    if m['test']:
        mk(m['d'], m['p'], m['seed'], m['shots'], m['out'], m['name']); made.append(m['name'])
BLOCK = {'0.001': (100, 2890), '0.0005': (10000, 11200), '0.002': (20000, 20500), '0.0003': (30000, 30460), '0.0001': (40000, 40460)}
PLAN = {'s3a': {'0.001': (24, 75000, 84011), '0.0005': (21, 75000, 84211), '0.002': (7, 75000, 84411),
                '0.0003': (4, 75000, 84511), '0.0001': (4, 75000, 84611)},
        's3as': {'0.001': (19, 100000, 85021), '0.0005': (15, 100000, 85221), '0.002': (5, 100000, 85421),
                 '0.0003': (3, 100000, 85521), '0.0001': (3, 100000, 85621)}}
NOISE = {'s3a': 'SI1000', 's3as': 'SD6'}
OFF = {'s3a': 3, 's3as': 7}
for d in PLAN:
    for p, (n, shots, s0) in PLAN[d].items():
        lo, hi = BLOCK[p]
        for i in range(n):
            N = lo + int(round((i + 0.5) * (hi - lo) / n)) + OFF[d]
            name = '%d_CMP_%s_%s_s%d' % (1800000000 + N, d, p, s0 + i)
            extra = ['--opt', 'D'] if (d == 's3a' and p in ('0.001', '0.0005')) else []
            mk(d, p, s0 + i, shots, '{DATA}/R5C_campaign/%s_%s_%s' % (d, NOISE[d], p), name, extra); made.append(name)
# decode-only Gf growth on the finished campaign s3as chunks (the engine, t60b and CAND steps already ran)
for k, s in enumerate((85001, 85002)):
    name = '%d_CMP_g_s3as_0.001_s%d' % (1800000101 + k, s)
    j = mk('s3as', '0.001', s, 150000, '{DATA}/R5C_campaign/s3as_SD6_0.001', name, queue=False)
    steps = [st for st in j['steps'] if st[0] == 'python' and ('g3a.py' in st[1] or 'g3a_points.py' in st[1])]
    if not DRY:
        json.dump({'id': name, 'cwd': '{PROTOSIM}', 'steps': steps}, open('%s/%s.json' % (Q, name), 'w'))
    made.append(name)
# decode-only Gf growth on R5G's reused s3arx chunks s75005-08 (s75001-04 already grown by R5G)
G3 = '{DATA}/R5G_set3a/code/g3a.py'
for k, s in enumerate(range(75005, 75009)):
    tag = '{DATA}/R5G_set3a/s3arx/s3arx.SI1000.0.001.s%d' % s
    pir = '{DATA}/R5G_set3a/s3arx/pir_s%d/s3arx_SI1000_0.001.pir' % s
    for only, sfx in (('prod', 'p'), ('rec', 'r')):
        name = '%d_CMP_g_%s_s3arx_s%d' % (1800000105 + 2 * k + (sfx == 'r'), sfx.upper(), s)
        out = '{DATA}/R5G_set3a/grow/s3arx.SI1000.0.001.s%d.g3a_%s' % (s, sfx)
        st = ['python', G3, 'chunk', tag, pir, '6.5e-06', 'SI1000', '--p', '0.001', '--only', only] + \
             (['--rec-min-db', '40'] if only == 'rec' else []) + ['--out', out + '.npz', '--work', '{DATA}/R5G_set3a/gwork', '>', out + '.log']
        if not DRY:
            json.dump({'id': name, 'cwd': '{PROTOSIM}', 'steps': [['tool', 'mkdir', '{DATA}/R5G_set3a/grow'], st]}, open('%s/%s.json' % (Q, name), 'w'))
        made.append(name)
if not DRY:
    json.dump(made, open(ORCH + '/s3a_swap_made.json', 'w'), indent=1)
print('made', len(made))
