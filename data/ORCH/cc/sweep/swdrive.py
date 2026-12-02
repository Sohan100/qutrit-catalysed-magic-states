"""Driver of the q training at every sweep point (swplan.points()). One pass reads the state of each point and takes
its next step, as follows:
  new     queue the q0 pass (TRAIN_CHUNKS training chunks decoded at q0), when the in-flight cap and the disk allow
  p1      once every chunk is done: hist at q0. If the q0 cut keeps at least GATE_K failures, queue the other four q
          on the same seeds (p2). Otherwise the rule's answer is q0 (chosen).
  p2      once every chunk is done at every q: hists and qtune.py. A winner at the grid edge queues one more q (p3).
  p3      once done: hist and qtune.py again (chosen).
  chosen  pack the point's training folders into one zstd tarball, check every file's md5 inside it against the
          original, and only then remove the folders (done). The hists in sweep/hist/train stay.
    python swdrive.py [--max-active N] [--reserve-gb G] [--dry]
Run on a node with the venv active. State in sweep/state/<family>_<p>.json, log in sweep/swdrive.log, tarballs in
@QCAT_ARCHIVE@/sw_train. A lock keeps two passes apart. Failed jobs stop a point until they are
requeued by hand (the cron check does this)."""
import fcntl, glob, json, os, shutil, subprocess, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import swplan as S  # noqa: E402
from swrun import BASE, R, missing  # noqa: E402
from qtune import score  # noqa: E402

ARCH = '@QCAT_ARCHIVE@/sw_train'
MD5ONE = '@QCAT_ARCHIVE@/cc_pools/md5one.sh'
JOBS = BASE + '/jobs'
STATE = HERE + '/state'
LEDGER = HERE + '/seeds_train.txt'
JOB_BASE = {'p3': 2400000000, 'p2': 2410000000, 'p1': 2420000000}   # finish points in flight before new ones
DRY = '--dry' in sys.argv


def opt(name, default):
    return type(default)(sys.argv[sys.argv.index(name) + 1]) if name in sys.argv else default


def log(msg):
    line = '%s %s' % (time.strftime('%Y-%m-%d %H:%M:%S'), msg)
    print(line, flush=True)
    if not DRY:
        open(HERE + '/swdrive.log', 'a').write(line + '\n')


def sfile(fam, p):
    return '%s/%s_%s.json' % (STATE, fam, p)


def load(fam, p):
    if os.path.exists(sfile(fam, p)):
        return json.load(open(sfile(fam, p)))
    st = dict(family=fam, p=p, phase='new', seeds=[], q0=S.qstr(S.q0(fam, p)))
    if (fam, p) in S.VALIDATION:   # trained before the driver existed, seeds in the ledger, q picked by qtune.py
        st['seeds'] = [int(l.split()[0]) for l in open(LEDGER) if l.split()[2:4] == [fam, p]]
        t = json.load(open('%s/qtune/%s_%s.json' % (HERE, fam, p)))
        st.update(phase='chosen', pick=t['pick'], decided=t['decided'])
    return st


def save(st):
    if not DRY:
        tmp = sfile(st['family'], st['p']) + '.tmp'
        json.dump(st, open(tmp, 'w'), indent=1)
        os.replace(tmp, sfile(st['family'], st['p']))


def free_gb():
    v = os.statvfs(BASE)
    return v.f_bavail * v.f_frsize / 1e9


def used_seeds():
    out = set()
    for f in (HERE + '/seeds_train.txt', HERE + '/seeds_ho.txt', HERE + '/../seeds.txt'):
        if os.path.exists(f):
            out |= {int(l.split()[0]) for l in open(f) if l.strip() and not l.startswith('#')}
    return out


def take_seeds(fam, p, n, qs):
    u = used_seeds(); seeds = []; s = S.TRAIN_FIRST
    while len(seeds) < n:
        if s not in u:
            seeds.append(s)
        s += 1
    if not DRY:
        with open(LEDGER, 'a') as led:
            for s in seeds:
                led.write('%d train %s %s %s q%s\n' % (s, fam, p, time.strftime('%Y-%m-%d %H:%M'), ','.join(qs)))
    return seeds


def queue(st, qs, phase, pidx):
    fam, p = st['family'], st['p']
    for i, s in enumerate(st['seeds']):
        jid = '%d_SW_train_%s_%s_s%d%s' % (JOB_BASE[phase] + 10 * pidx + i, fam, p, s, '' if phase == 'p1' else '_' + phase)
        job = {'id': jid, 'cwd': '{PROTOSIM}',
               'steps': [['python', '{DATA}/ORCH/cc/sweep/swrun.py', 'train', fam, p, str(s), ','.join(qs)]]}
        if not DRY:
            tmp = '%s/queue/.%s.tmp' % (JOBS, jid)
            json.dump(job, open(tmp, 'w'), indent=1)
            os.replace(tmp, '%s/queue/%s.json' % (JOBS, jid))
    log('%s %s: queued %s, %d chunks, q %s' % (fam, p, phase, len(st['seeds']), ','.join(qs)))


def failed_jobs(fam, p):
    return sorted(glob.glob('%s/failed/*_SW_train_%s_%s_s*' % (JOBS, fam, p)))


def complete(st, qs):
    return all(not missing('train', st['family'], st['p'], q, s) for s in st['seeds'] for q in qs)


def board(fam, p, q):
    r = subprocess.run(['bash', HERE + '/swboard.sh', 'train', fam, p, q], capture_output=True, text=True)
    if r.returncode or not os.path.exists('%s/hist/train/%s_%s_q%s_SF0c53.json' % (HERE, fam, p, q)):
        log('%s %s: swboard failed at q %s: %s' % (fam, p, q, (r.stdout + r.stderr)[-300:].replace('\n', ' | ')))
        return False
    return True


def tune(fam, p):
    r = subprocess.run([sys.executable, HERE + '/qtune.py', fam, p], capture_output=True, text=True)
    for line in r.stdout.splitlines():
        log('   ' + line)
    return json.load(open('%s/qtune/%s_%s.json' % (HERE, fam, p)))


def step(st, pidx, active, free):
    fam, p, ph, q0 = st['family'], st['p'], st['phase'], st['q0']
    if ph in ('p1', 'p2', 'p3') and failed_jobs(fam, p):
        log('%s %s: waiting, failed jobs: %s' % (fam, p, ' '.join(os.path.basename(f) for f in failed_jobs(fam, p))))
        return
    if ph == 'new':
        if active >= opt('--max-active', 6) or free < opt('--reserve-gb', 6.0):
            return
        st['seeds'] = take_seeds(fam, p, S.TRAIN_CHUNKS, [q0])
        queue(st, [q0], 'p1', pidx)
        st['phase'] = 'p1'
    elif ph == 'p1' and complete(st, [q0]):
        if DRY or not board(fam, p, q0):
            return
        r = score('%s/hist/train/%s_%s_q%s_SF0c53.json' % (HERE, fam, p, q0), S.target(p))
        st['q0_score'] = r
        if r['k'] >= S.GATE_K:
            qs = [q0] + [q for q in S.q_grid(fam, p) if q != q0]
            queue(st, qs, 'p2', pidx)
            st['phase'] = 'p2'
        else:
            log('%s %s: q0 cut keeps %d failures (< %d), the rule keeps q0 = %s' % (fam, p, r['k'], S.GATE_K, q0))
            json.dump(dict(family=fam, p=p, T=S.target(p), q0=q0, rows={q0: r}, best=q0, decided=False, edge=False,
                           pick=q0, gated=True), open('%s/qtune/%s_%s.json' % (HERE, fam, p), 'w'), indent=1)
            st.update(phase='chosen', pick=q0, decided=False)
    elif ph == 'p2' and complete(st, S.q_grid(fam, p)):
        if DRY or not all(board(fam, p, q) for q in S.q_grid(fam, p)):
            return
        t = tune(fam, p)
        if t['edge']:
            qx = S.qstr(float(t['best']) * (2 if float(t['best']) >= max(map(float, S.q_grid(fam, p))) else 0.5))
            st['q_ext'] = qx
            queue(st, [q0, qx], 'p3', pidx)
            st['phase'] = 'p3'
        else:
            st.update(phase='chosen', pick=t['pick'], decided=t['decided'])
    elif ph == 'p3' and complete(st, [st['q_ext']]):
        if DRY or not board(fam, p, st['q_ext']):
            return
        t = tune(fam, p)
        st.update(phase='chosen', pick=t['pick'], decided=t['decided'], edge_again=t['edge'])
    elif ph == 'chosen' and not st.get('compress_error'):
        if not DRY:
            pack(st)
    else:
        return
    save(st)


def pack(st):
    fam, p = st['family'], st['p']
    name = '%s_%s' % (fam, p)
    top = R + '/out/sw/train'
    if not os.path.isdir('%s/%s' % (top, name)):
        st['phase'] = 'done'; return
    os.makedirs(ARCH, exist_ok=True)
    A = '%s/%s' % (ARCH, name)
    sh = ('set -o pipefail; cd %s && find %s -type f -print0 | sort -z | xargs -0 md5sum > %s.md5 && '
          'tar -cf - %s | nice -n 19 zstd -15 -T1 -q > %s.tar.zst.part && mv %s.tar.zst.part %s.tar.zst && '
          'zstd -dc %s.tar.zst | tar -xf - --to-command=%s | sort -k2 > %s.check && '
          'cmp -s <(sort -k2 %s.md5) %s.check') % (top, name, A, name, A, A, A, A, MD5ONE, A, A, A)
    r = subprocess.run(['bash', '-c', sh], capture_output=True, text=True)
    if r.returncode:
        st['compress_error'] = (r.stdout + r.stderr)[-300:]
        log('%s %s: STOP, packing failed or md5 mismatch, folders kept: %s' % (fam, p, st['compress_error']))
        return
    mb = os.path.getsize(A + '.tar.zst') / 1e6
    shutil.rmtree('%s/%s' % (top, name))
    st['phase'] = 'done'; st['archive'] = A + '.tar.zst'
    log('%s %s: training folders packed (%.0f MB), all md5 match, folders removed. q = %s' % (fam, p, mb, st['pick']))


def main():
    os.makedirs(STATE, exist_ok=True)
    lock = open(STATE + '/.lock', 'w')
    try:
        fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except OSError:
        print('another pass is running'); return
    pts = S.points()
    states = [load(f, p) for f, p in pts]
    for i, st in enumerate(states):
        active = sum(s['phase'] in ('p1', 'p2', 'p3') for s in states)
        step(st, i, active, free_gb())
    left = [s for s in states if s['phase'] != 'done']
    summary = {}
    for s in states:
        summary[s['phase']] = summary.get(s['phase'], 0) + 1
    print('points by phase: %s, free %.1f GB' % (summary, free_gb()))
    if not left and not DRY:
        open(STATE + '/ALLDONE', 'w').write(time.strftime('%Y-%m-%d %H:%M:%S\n'))
        log('ALL POINTS DONE')


if __name__ == '__main__':
    main()
