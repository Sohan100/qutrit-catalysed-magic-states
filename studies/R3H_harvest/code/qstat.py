"""Queue keeper of agent R3H (round 3): status of the laptop queue, new failures with their log tails, and the
top-up of the queue from the hold_* folders (oldest first) when fewer than MIN jobs wait.

    python3 qstat.py [--topup] [--min 20]

Moved hold jobs are renamed <epoch>_H<seq>_<original name> so they queue behind the jobs already waiting, in the
order they were moved (hold_B first: round 1; then hold_R2K and hold_R2M by their epoch prefix).
State (seen failures, moves) is kept in @QCAT_ROOT@/studies/R3H_harvest/state.json.
"""
import glob, json, os, re, sys, time

J = os.path.expanduser('~/mnt/qcat/jobs')
S = os.path.expanduser('~/mnt/qcat/studies/R3H_harvest/state.json')
MIN = 20
if '--min' in sys.argv:
    MIN = int(sys.argv[sys.argv.index('--min') + 1])
st = json.load(open(S)) if os.path.exists(S) else dict(seen_failed=[], moved=[], requeued=[], seq=0)

q = sorted(os.path.basename(f) for f in glob.glob(J + '/queue/*.json'))
run = sorted(os.path.basename(f) for f in glob.glob(J + '/running/*.json'))
done = [f for f in glob.glob(J + '/done/*.json') if not f.endswith('.result.json')]
failed = sorted(os.path.basename(f) for f in glob.glob(J + '/failed/*.json') if not f.endswith('.result.json'))
hold = {h: sorted(os.path.basename(f) for f in glob.glob(J + '/' + h + '/*.json')) for h in ('hold_B', 'hold_R2K', 'hold_R2M')}
now = time.time()
print('%s UTC  queue %d  running %d  done %d  failed %d  hold %s' % (
    time.strftime('%H:%M:%S', time.gmtime()), len(q), len(run), len(done), len(failed),
    ' '.join('%s:%d' % (h, len(v)) for h, v in hold.items())))
for w in glob.glob(J + '/worker_*.json'):
    try:
        hb = json.load(open(w))
        print('  heartbeat %s age %.0f s, active %d, done %d, failed %d' % (
            hb['host'], now - os.path.getmtime(w), len(hb['active']), hb['done'], hb['failed']))
    except Exception as e:
        print('  heartbeat', w, e)
for r in run:
    name = r.split('__', 1)[1]
    logs = sorted(glob.glob(J + '/logs/' + name[:-5] + '.*.log'), key=os.path.getmtime, reverse=True)
    age = (now - os.path.getmtime(logs[0])) / 60 if logs else -1
    nsteps = sum(1 for l in open(logs[0], encoding='utf-8', errors='replace') if l.startswith('$ ')) if logs else 0
    print('  run %-60s log idle %5.1f min, step %d' % (name[:60], age, nsteps))
new = [f for f in failed if f not in st['seen_failed']]
for f in new:
    print('NEW FAILURE', f)
    for lg in glob.glob(J + '/logs/' + f[:-5] + '.*.log'):
        txt = open(lg, encoding='utf-8', errors='replace').read()
        print('  --- tail of', os.path.basename(lg))
        print('\n'.join('  | ' + l[:300] for l in txt.splitlines()[-25:]))
if '--ack' in sys.argv:
    st['seen_failed'] = sorted(set(st['seen_failed']) | set(new))
if '--topup' in sys.argv and len(q) < MIN:
    order = list(hold['hold_B'])
    rest = [(h, f) for h in ('hold_R2K', 'hold_R2M') for f in hold[h]]
    rest.sort(key=lambda x: int(re.match(r'(\d+)_', x[1]).group(1)) if re.match(r'(\d+)_', x[1]) else 0)
    cand = [('hold_B', f) for f in order] + rest
    need = MIN - len(q)
    ep = int(now)
    for h, f in cand[:need]:
        st['seq'] += 1
        dst = '%d_H%03d_%s' % (ep, st['seq'], f)
        os.rename(J + '/' + h + '/' + f, J + '/queue/' + dst)
        st['moved'].append([h, f, dst, time.strftime('%H:%M:%S', time.gmtime())])
        print('MOVED %s/%s -> queue/%s' % (h, f, dst))
json.dump(st, open(S, 'w'), indent=1)
