"""Run qcat jobs on the UC Davis physics lab nodes, driven from this laptop through physauth.

    py -3 tools/qcat_cluster.py push [JOB_FILES_OR_DIRS ...] [--dry-run]
    py -3 tools/qcat_cluster.py start [--nodes hertz,glaser] [--threads N] [--idle-exit SECONDS] [--dry-run]
    py -3 tools/qcat_cluster.py status
    py -3 tools/qcat_cluster.py pull [--dry-run]

push   Uploads the code that changed (tools/qcat_files.py decides what is code) to BASE on the cluster's shared home,
       rewriting @QCAT_ROOT@ to BASE in text files as setup_cluster.sh does. Rebuilds the engine when its source changed,
       uploads the input files the jobs read, and queues the jobs. Jobs come from jobs/to_cluster/ unless files or
       folders are given. Each queued job moves to jobs/on_cluster/, so the laptop worker never runs it as well.
start  Starts one worker on every usable node that has none, with one thread per idle core.
status Queue counts, live workers and runtimes on the cluster, and what the laptop has waiting or out.
pull   Downloads every file the cluster wrote under BASE since the last pull (outputs, finished job files, logs) into
       @QCAT_ROOT@, rewriting BASE back to @QCAT_ROOT@ in small text files. Each finished job then leaves jobs/on_cluster/,
       because its job file now sits in jobs/done/ or jobs/failed/ next to its .result.json.

The cluster side was set up once with setup_cluster.sh (see BASE/CLUSTER_NOTES.md). The bridge keeps its own state in
BASE/.bridge/: manifest.json (hash of every file it uploaded), pushes.log, workers.log and the last_pull marker.
"""
import argparse, glob, hashlib, io, json, os, re, subprocess, sys, tarfile, time

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import qcat_files  # noqa: E402
import track_code  # noqa: E402

SSH = r'C:\Windows\System32\OpenSSH\ssh.exe'
SSH_OPTS = ['-o', 'BatchMode=yes', '-o', 'LogLevel=ERROR']
GATEWAY = 'physauth'
NODES = 'shull waals lamb taylor friedman hertz kendall ramsey kusch born bloch zernike moessbauer segre cherenkov glaser'
BASE = '/nfs/home/sohan100/LBL/qcat'   # exists on every node and on physauth; /home/sohan100 is missing on hertz
STATE = BASE + '/.bridge'
LIVE = qcat_files.LIVE
LOCAL_JOBS = LIVE + '/jobs'
REMOTE_TOOLS = qcat_files.REPO + '/tools/remote'

# Text files get @QCAT_ROOT@ rewritten to BASE on the way up and back on the way down (setup_cluster.sh's list).
PUSH_TEXT = ('.py', '.sh', '.json', '.pir', '.md', '.txt', '.stim')
PULL_TEXT = ('.json', '.log', '.txt', '.md')
PULL_TEXT_MAX = 50_000_000
INPUT_DIR_MAX = 100_000_000   # a job argument naming a folder or a file prefix uploads it only up to this size
                              # (push --max-input-mb); R10A growth reruns read about 34 MB of pass outputs per seed
SIBLING_FOLDER_MAX = 5_000_000   # a named file brings its whole folder up to this size (a pir_s* folder is ~1 MB)
ENGINE_DIR = 'root/home/claude/work/protosim/engine'
ENGINE_SMOKE = 'root/home/claude/work/protosim/runs/pir/dev22q_SD6_0.001.pir'
# Cluster-only copies of files that live under data/ORCH/cluster/ on the laptop.
BASE_FILES = {'worker_cluster.py': 'data/ORCH/cluster/worker_cluster.py',
              'run_worker_node.sh': 'data/ORCH/cluster/run_worker_node.sh',
              'setup_cluster.sh': 'data/ORCH/cluster/setup_cluster.sh',
              'README_CLUSTER.md': 'data/ORCH/cluster/README_CLUSTER.md'}
NODE_SSH = 'ssh -o BatchMode=yes -o ConnectTimeout=8 -o LogLevel=ERROR -o StrictHostKeyChecking=accept-new'


# ---------------------------------------------------------------- remote helpers

def ssh(cmd, data=None, check=True):
    """Run a shell command on physauth; data goes to its stdin. Returns stdout as text."""
    r = subprocess.run([SSH] + SSH_OPTS + [GATEWAY, cmd], input=data, capture_output=True)
    if check and r.returncode != 0:
        sys.exit('physauth command failed (%d): %s\n%s' % (r.returncode, cmd[:200], r.stderr.decode(errors='replace')))
    return r.stdout.decode(errors='replace')


def bash(script, check=True):
    """Run a bash script on physauth (sent on stdin, so it needs no quoting)."""
    return ssh('bash -s', script.encode(), check)


def probe_nodes(nodes):
    """{node: (cores, load1, workers)} for every node that accepts a login."""
    out = bash('''
probe() {
  r=$(%s "$1" 'echo "$(nproc) $(cut -d" " -f1 /proc/loadavg) $(pgrep -u "$USER" -fc "[w]orker_cluster.py run")"' 2>/dev/null </dev/null)
  [ $? -eq 0 ] && echo "$1 ${r##*$'\\n'}"
}
for n in %s; do probe $n & done; wait
''' % (NODE_SSH, ' '.join(nodes)))
    res = {}
    for line in out.splitlines():
        f = line.split()
        if len(f) == 4:
            res[f[0]] = (int(f[1]), float(f[2]), int(f[3]))
    return res


# ---------------------------------------------------------------- local helpers

def sha(data):
    return hashlib.sha256(data).hexdigest()


def to_cluster_bytes(rel, data):
    if rel.lower().endswith(PUSH_TEXT) and b'@QCAT_ROOT@' in data:
        data = data.replace(b'@QCAT_ROOT@', BASE.encode())
    return data


def local_path(arg):
    """Map a job argument with placeholders to a local path under @QCAT_ROOT@, or None."""
    m = {'{DATA}': LIVE + '/data', '{PROTOSIM}': LIVE + '/root/home/claude/work/protosim',
         '{SCRATCH}': LIVE + '/root/tmp/claude-0/scratch', '{ROOT}': LIVE + '/root', '{HOME}': LIVE, '{CODE}': LIVE}
    if '{' not in arg:
        return None
    for k, v in m.items():
        arg = arg.replace(k, v)
    return None if '{' in arg else arg


def job_inputs(job):
    """Files under @QCAT_ROOT@ that a job's steps read: arguments naming an existing file, a small folder, or a file prefix
    (like rt_outer.py's circuit prefix). Arguments inside folders the job creates, and redirect targets, are outputs.
    An argument SRC::DST (stage.py's input and output stems) counts as two arguments.

    A named file brings its neighbours: code finds companions from a file's path (X.pir -> X.outer.json, the
    rtx_*.lut2.json tables next to it), so the whole folder comes along when it is small, else the files sharing X."""
    made, args = [], []
    for step in job.get('steps', []):
        if step[:2] == ['tool', 'mkdir'] and len(step) > 2:
            made.append(local_path(step[2]) or '')
        for i, a in enumerate(step):
            if i > 0 and step[i - 1] == '>':
                continue
            a = a.split('=', 1)[1] if re.match(r'^[A-Za-z_]+=', a) else a
            args += a.split('::')
    files, notes = set(), []
    for a in args:
        p = local_path(a)
        if not p or any(m and (p == m or p.startswith(m + '/')) for m in made):
            continue
        if os.path.isfile(p):
            d = os.path.dirname(p)
            folder = [x.replace('\\', '/') for x in glob.glob(glob.escape(d) + '/*') if os.path.isfile(x)]
            if sum(os.path.getsize(x) for x in folder) <= SIBLING_FOLDER_MAX:
                files.update(folder)
            else:
                files.update(x.replace('\\', '/') for x in glob.glob(glob.escape(os.path.splitext(p)[0]) + '.*'))
            files.add(p)
            continue
        if os.path.isdir(p):
            cand = [os.path.join(dp, f).replace('\\', '/') for dp, dn, fn in os.walk(p) for f in fn]
        else:
            d, stem = os.path.split(p)
            cand = [x.replace('\\', '/') for x in glob.glob(glob.escape(d) + '/' + glob.escape(stem) + '*')
                    if os.path.isfile(x)]
        if not cand:
            continue
        size = sum(os.path.getsize(x) for x in cand)
        if size > INPUT_DIR_MAX:
            notes.append('%s: %.0f MB, not uploaded (over %d MB; see --max-input-mb)'
                         % (a, size / 1e6, INPUT_DIR_MAX // 1e6))
        else:
            files.update(cand)
    return files, notes


def rel_of(path):
    return os.path.relpath(path, LIVE).replace('\\', '/')


# ---------------------------------------------------------------- remote tools (labrun, qcat-status, ...)

def ensure_remote_tools():
    names = sorted(os.listdir(REMOTE_TOOLS))
    have = dict(reversed(l.split()[:2]) for l in bash(
        'cd ~/bin 2>/dev/null && sha256sum %s 2>/dev/null; true' % ' '.join(names)).splitlines() if len(l.split()) >= 2)
    for n in names:
        data = open(os.path.join(REMOTE_TOOLS, n), 'rb').read().replace(b'\r\n', b'\n')
        if have.get(n) != sha(data):
            ssh('mkdir -p ~/bin && cat > ~/bin/%s.new && chmod 755 ~/bin/%s.new && mv ~/bin/%s.new ~/bin/%s'
                % (n, n, n, n), data)
            print('installed ~/bin/%s on the cluster' % n)


# ---------------------------------------------------------------- push

def push(sources, dry_run):
    commit = track_code.head()

    # Code, plus the cluster copies of the worker scripts at BASE's top level.
    code = qcat_files.select(LIVE)
    for top, rel in BASE_FILES.items():
        if rel in code:
            code[top] = code[rel]

    # Jobs and the inputs they read.
    os.makedirs(LOCAL_JOBS + '/to_cluster', exist_ok=True)
    job_files = []
    for s in sources or [LOCAL_JOBS + '/to_cluster']:
        s = s.replace('\\', '/')
        job_files += sorted(glob.glob(s + '/*.json')) if os.path.isdir(s) else [s]
    job_files = [j for j in job_files if not j.endswith('.result.json')]
    remote_jobs = set(bash('cd %s/jobs 2>/dev/null && ls queue done failed running 2>/dev/null | '
                           'sed "s/^.*__//"; true' % BASE).split())
    jobs, skipped, inputs, notes = [], [], {}, []
    for jf in job_files:
        # Inputs go up even for jobs already on the cluster (a requeued job may need what an earlier push missed);
        # the job itself is never queued twice.
        name = os.path.basename(jf)
        files, n = job_inputs(json.load(open(jf)))
        notes += ['%s: %s' % (name, x) for x in n]
        for f in files:
            rel = rel_of(f)
            if not rel.startswith('..') and rel not in code:
                inputs[rel] = f
        if name in remote_jobs:
            skipped.append(name)
        else:
            jobs.append(jf)

    manifest = json.loads(ssh('cat %s/manifest.json 2>/dev/null || echo "{}"' % STATE) or '{}')
    new_manifest = dict(manifest)
    upload = {}
    for rel, path in list(code.items()) + list(inputs.items()):
        if rel in code:
            data = to_cluster_bytes(rel, open(path, 'rb').read())
            key = sha(data)
        elif rel.lower().endswith(PUSH_TEXT) and os.path.getsize(path) <= PULL_TEXT_MAX:
            # Text inputs (circuit metadata, specs) name files by @QCAT_ROOT@ path too, so they get the same rewrite as
            # code. The "input2" key re-sends text inputs that earlier pushes uploaded unrewritten.
            st = os.stat(path)
            data = to_cluster_bytes(rel, open(path, 'rb').read())
            key = 'input2:%d:%d' % (st.st_size, int(st.st_mtime))
        else:
            st = os.stat(path)
            key, data = 'input:%d:%d' % (st.st_size, int(st.st_mtime)), None
        if manifest.get(rel) != key:
            upload[rel] = (path, data)
        new_manifest[rel] = key

    engine_files = sorted(r for r in code if r.startswith(ENGINE_DIR + '/'))
    engine_hash = sha(b''.join(to_cluster_bytes(r, open(code[r], 'rb').read()) for r in engine_files))
    rebuild = manifest.get('.engine') != engine_hash
    new_manifest['.engine'] = engine_hash
    req = code.get('requirements.txt')
    req_hash = sha(open(req, 'rb').read()) if req else ''
    if manifest.get('.requirements', req_hash) != req_hash:
        print('NOTE: requirements.txt changed since the cluster venv was built; update it on a node with '
              'venv/bin/pip before relying on new packages.')
    new_manifest['.requirements'] = req_hash

    size = sum(os.path.getsize(p) for p, _ in upload.values())
    print('push from %s (repo %s): %d code and input files to upload (%.1f MB) of %d tracked; %d jobs to queue, '
          '%d already on the cluster; engine %s'
          % (LIVE, commit, len(upload), size / 1e6, len(new_manifest) - 2, len(jobs), len(skipped),
             'rebuild' if rebuild else 'unchanged'))
    for rel in sorted(upload)[:20]:
        print('  upload', rel)
    if len(upload) > 20:
        print('  ... and %d more' % (len(upload) - 20))
    for n in notes:
        print('  NOTE', n)
    if skipped:
        print('  already on the cluster (not queued again):', ' '.join(skipped[:10]) + (' ...' if len(skipped) > 10 else ''))
    if dry_run:
        return

    ensure_remote_tools()
    stamp = time.strftime('%Y%m%d-%H%M%S')
    tmp = os.path.join(os.environ.get('TEMP', '.'), 'qcat_push_%s.tgz' % stamp)
    with tarfile.open(tmp, 'w:gz') as tar:
        def add(arc, data, mtime):
            ti = tarfile.TarInfo(arc)
            ti.size, ti.mtime, ti.mode = len(data), int(mtime), 0o755 if arc.endswith('.sh') else 0o644
            tar.addfile(ti, io.BytesIO(data))
        for rel, (path, data) in sorted(upload.items()):
            if data is None:
                tar.add(path, arcname=rel)
            else:
                add(rel, data, os.path.getmtime(path))
        for jf in jobs:
            add('.bridge/incoming/' + os.path.basename(jf), to_cluster_bytes('x.json', open(jf, 'rb').read()),
                time.time())
        add('.bridge/manifest.json', json.dumps(new_manifest, indent=0, sort_keys=True).encode(), time.time())
    ssh('mkdir -p %s && tar xzf - -C %s --no-same-owner' % (BASE, BASE), open(tmp, 'rb').read())
    os.remove(tmp)

    msg = bash('''
set -e
cd %(base)s
mkdir -p jobs/queue jobs/running jobs/done jobs/failed jobs/logs
[ -e %(state)s/last_pull ] || touch %(state)s/last_pull
n=0
for f in %(state)s/incoming/*.json; do
  [ -e "$f" ] || continue
  mv -n "$f" jobs/queue/ && n=$((n+1))
done
echo "queued $n jobs; jobs/queue now holds $(ls jobs/queue | wc -l)"
echo "$(date +%%Y%%m%%d-%%H%%M%%S) commit=%(commit)s files=%(files)d jobs=$n" >> %(state)s/pushes.log
''' % dict(base=BASE, state=STATE, commit=commit, files=len(upload)))
    print(msg.strip())

    os.makedirs(LOCAL_JOBS + '/on_cluster', exist_ok=True)
    for jf in jobs:
        dst = LOCAL_JOBS + '/on_cluster/' + os.path.basename(jf)
        if os.path.abspath(jf) != os.path.abspath(dst):
            os.replace(jf, dst)
    if jobs:
        print('moved %d job files to %s/on_cluster' % (len(jobs), LOCAL_JOBS))

    if rebuild:
        build_engine()


def build_engine():
    out = bash('''
for n in %(nodes)s; do
  %(ssh)s "$n" 'command -v g++ >/dev/null' 2>/dev/null </dev/null || continue
  echo "building on $n"
  %(ssh)s "$n" 'cd %(base)s && g++ -O3 -std=c++17 -o bin/protosim.new %(src)s && mv bin/protosim.new bin/protosim && ./bin/protosim %(smoke)s zero shots=20 | head -c 100' </dev/null
  exit $?
done
echo "no reachable node has g++; bin/protosim was not rebuilt"
exit 1
''' % dict(nodes=NODES, ssh=NODE_SSH, base=BASE, src=ENGINE_DIR + '/protosim.cpp', smoke=ENGINE_SMOKE), check=False)
    print(out.strip())


# ---------------------------------------------------------------- start

def start(nodes, threads, idle_exit, dry_run):
    queued = int(ssh('ls %s/jobs/queue 2>/dev/null | wc -l' % BASE).strip() or 0)
    if not queued:
        print('jobs/queue on the cluster is empty; push jobs first.')
        return
    ensure_remote_tools()
    found = probe_nodes(nodes)
    print('%d jobs queued. %d of %d nodes accept a login.' % (queued, len(found), len(nodes)))
    for n in nodes:
        if n not in found:
            print('  %-11s unreachable or refuses the key' % n)
            continue
        cores, load, workers = found[n]
        t = threads or max(0, cores - int(load + 0.5))
        if workers:
            print('  %-11s already runs a worker' % n)
        elif t < 1:
            print('  %-11s busy (load %.2f on %d cores), skipped' % (n, load, cores))
        elif dry_run:
            print('  %-11s would start a worker with %d threads (load %.2f on %d cores)' % (n, t, load, cores))
        else:
            out = ssh("~/bin/labrun -n 1 -H %s -C %s -- env BASE=%s THREADS=%d IDLE_EXIT=%d bash run_worker_node.sh"
                      % (n, BASE, BASE, t, idle_exit))
            run_id = out.strip().splitlines()[-1] if out.strip() else '?'
            ssh('echo "$(date +%%Y%%m%%d-%%H%%M%%S) %s run=%s threads=%d" >> %s/workers.log' % (n, run_id, t, STATE))
            print('  %-11s started a worker with %d threads (labrun run %s)' % (n, t, run_id))


# ---------------------------------------------------------------- status

def status():
    ensure_remote_tools()
    print(ssh('~/bin/qcat-status %s' % BASE).rstrip())
    print(ssh('tail -n 1 %s/pushes.log 2>/dev/null | sed "s/^/  last push: /"; '
              'test -e %s/last_pull && echo "  last pull: $(date -r %s/last_pull "+%%Y%%m%%d-%%H%%M%%S")"; true'
              % (STATE, STATE, STATE)).rstrip())
    for d in ('to_cluster', 'on_cluster'):
        n = len([f for f in glob.glob(LOCAL_JOBS + '/%s/*.json' % d)])
        print('  laptop jobs/%s: %d' % (d, n))


# ---------------------------------------------------------------- pull

def pull(dry_run):
    manifest = json.loads(ssh('cat %s/manifest.json 2>/dev/null || echo "{}"' % STATE) or '{}')
    if not manifest:
        sys.exit('nothing was pushed with this bridge yet, so there is nothing to pull')
    start_ts = ssh('date +%s').strip()
    listing = ssh('cd %s && find data root jobs/done jobs/failed jobs/logs -type f -newer .bridge/last_pull '
                  '-printf "%%T@ %%s %%p\\n" 2>/dev/null; true' % BASE)
    running = int(ssh('ls %s/jobs/running | wc -l' % BASE).strip() or 0)
    want, conflicts, total = [], [], 0
    for line in listing.splitlines():
        mt, size, rel = line.split(' ', 2)
        if rel in manifest:
            continue   # code or an input this bridge uploaded
        lp = LIVE + '/' + rel
        if os.path.exists(lp) and os.path.getmtime(lp) > float(mt) + 2:
            conflicts.append(rel)
            continue
        want.append(rel)
        total += int(size)
    print('pull: %d files (%.1f MB) changed on the cluster since the last pull; %d skipped because the laptop copy '
          'is newer' % (len(want), total / 1e6, len(conflicts)))
    for rel in conflicts[:10]:
        print('  kept laptop copy:', rel)
    if running:
        print('  NOTE: %d jobs are still running; their outputs may be partial until the next pull' % running)
    if dry_run:
        return
    if want:
        download(want, start_ts)
    settle_jobs()


def download(want, start_ts):
    proc = subprocess.Popen([SSH] + SSH_OPTS + [GATEWAY, 'cd %s && tar czf - -T -' % BASE],
                            stdin=subprocess.PIPE, stdout=subprocess.PIPE)
    proc.stdin.write(('\n'.join(want) + '\n').encode())
    proc.stdin.close()
    root = os.path.abspath(LIVE)
    n = 0
    with tarfile.open(fileobj=proc.stdout, mode='r|gz') as tar:
        for m in tar:
            if not m.isfile():
                continue
            dst = os.path.abspath(os.path.join(root, m.name))
            if not dst.startswith(root + os.sep):
                print('  refused unsafe path', m.name)
                continue
            data = tar.extractfile(m).read()
            if m.name.lower().endswith(PULL_TEXT) and len(data) < PULL_TEXT_MAX:
                data = data.replace(BASE.encode(), b'@QCAT_ROOT@')
            os.makedirs(os.path.dirname(dst), exist_ok=True)
            with open(dst, 'wb') as f:
                f.write(data)
            os.utime(dst, (m.mtime, m.mtime))
            n += 1
    if proc.wait() != 0:
        sys.exit('download failed; the last_pull marker was not moved, so the next pull retries')
    ssh('touch -d @%s %s/last_pull' % (start_ts, STATE))
    print('wrote %d files into %s' % (n, LIVE))


def settle_jobs():
    """Move each job whose result came back from jobs/on_cluster to jobs/done or jobs/failed, next to its
    .result.json, the way the laptop worker files a finished job. (The cluster worker moves job files by renaming,
    which keeps their old mtime, so the result file is the reliable sign that a job finished.)"""
    moved = {'done': 0, 'failed': 0}
    for jf in glob.glob(LOCAL_JOBS + '/on_cluster/*.json'):
        name = os.path.basename(jf)
        for d in ('done', 'failed'):
            if os.path.exists('%s/%s/%s.result.json' % (LOCAL_JOBS, d, name[:-5])):
                os.replace(jf, '%s/%s/%s' % (LOCAL_JOBS, d, name))
                moved[d] += 1
                break
    print('finished jobs filed on the laptop: %d done, %d failed; %d still out on the cluster'
          % (moved['done'], moved['failed'], len(glob.glob(LOCAL_JOBS + '/on_cluster/*.json'))))


def main():
    global INPUT_DIR_MAX
    ap = argparse.ArgumentParser(description=__doc__.split('\n')[0])
    sub = ap.add_subparsers(dest='cmd', required=True)
    p = sub.add_parser('push')
    p.add_argument('sources', nargs='*', help='job files or folders (default jobs/to_cluster)')
    p.add_argument('--max-input-mb', type=float, default=INPUT_DIR_MAX / 1e6,
                   help='largest folder or file prefix a job argument may upload (default %(default).0f)')
    p.add_argument('--dry-run', action='store_true')
    p = sub.add_parser('start')
    p.add_argument('--nodes', default=NODES.replace(' ', ','))
    p.add_argument('--threads', type=int, default=0, help='threads per node (default: idle cores)')
    p.add_argument('--idle-exit', type=int, default=900, help='a worker exits after this many idle seconds')
    p.add_argument('--dry-run', action='store_true')
    sub.add_parser('status')
    p = sub.add_parser('pull')
    p.add_argument('--dry-run', action='store_true')
    a = ap.parse_args()
    if a.cmd == 'push':
        INPUT_DIR_MAX = int(a.max_input_mb * 1e6)
        push(a.sources, a.dry_run)
    elif a.cmd == 'start':
        start(a.nodes.replace(',', ' ').split(), a.threads, a.idle_exit, a.dry_run)
    elif a.cmd == 'status':
        status()
    else:
        pull(a.dry_run)


if __name__ == '__main__':
    main()
