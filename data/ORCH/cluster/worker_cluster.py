"""qcat job worker (cluster copy of worker.py, adds --idle-exit): runs simulation and decoding jobs from a shared queue.

    python worker.py run  --home @QCAT_ROOT@ --code @QCAT_ROOT@ [--threads N]
    python worker.py tool gz FILE | gunzip FILE | rm FILE... | mkdir DIR | cp SRC DST | mv SRC DST

HOME holds the shared queue and data (jobs/, data/). CODE holds this machine's installed package (root/) and its
engine binary (win/protosim.exe on Windows, bin/protosim elsewhere). On Windows both are @QCAT_ROOT@.

Folders under HOME/jobs: queue/ (*.json job files, taken in name order), running/, done/, failed/, logs/.
A job file is {"id": str, "steps": [[argv...], ...], "cwd": optional str}. argv[0] is "python" (this interpreter),
"protosim" (the engine) or "tool" (this script's tool subcommand). Placeholders in every argument:
{HOME}, {CODE}, {ROOT} = CODE/root, {PROTOSIM} = ROOT@QCAT_ROOT@/root/home/claude/work/protosim, {SCRATCH} = ROOT@QCAT_ROOT@/root/tmp/claude-0/scratch,
{DATA} = HOME/data. A heartbeat file HOME/jobs/worker_<host>.json is rewritten every 30 s. Create HOME/jobs/STOP to
make every worker finish its running jobs and exit.
"""
import argparse, glob, gzip, json, os, platform, shutil, socket, subprocess, sys, threading, time

ALLOWED = ('python', 'protosim', 'tool')


def tool(args):
    cmd, rest = args[0], args[1:]
    if cmd == 'gz':
        src = rest[0]
        with open(src, 'rb') as f, gzip.open(src + '.gz', 'wb', compresslevel=1) as g:
            shutil.copyfileobj(f, g, 1 << 22)
        os.remove(src)
    elif cmd == 'gunzip':
        src = rest[0]
        dst = src[:-3] if src.endswith('.gz') else src + '.out'
        with gzip.open(src, 'rb') as f, open(dst, 'wb') as g:
            shutil.copyfileobj(f, g, 1 << 22)
    elif cmd == 'rm':
        for p in rest:
            if os.path.isdir(p):
                shutil.rmtree(p, ignore_errors=True)
            elif os.path.exists(p):
                os.remove(p)
    elif cmd == 'mkdir':
        os.makedirs(rest[0], exist_ok=True)
    elif cmd == 'cp':
        shutil.copyfile(rest[0], rest[1])
    elif cmd == 'mv':
        os.replace(rest[0], rest[1])
    else:
        raise SystemExit('unknown tool ' + cmd)


def subst(s, M):
    for k, v in M.items():
        s = s.replace('{' + k + '}', v)
    return s


class Worker:
    def __init__(self, home, code, threads, idle_exit=0):
        self.home = home.replace('\\', '/').rstrip('/')
        self.code = code.replace('\\', '/').rstrip('/')
        self.threads = threads
        self.idle_exit = idle_exit
        self.host = socket.gethostname() + ('-win' if os.name == 'nt' else '-' + platform.system().lower())
        root = self.code + '/root'
        self.M = {'HOME': self.home, 'CODE': self.code, 'ROOT': root, 'PROTOSIM': root + '@QCAT_ROOT@/root/home/claude/work/protosim',
                  'SCRATCH': root + '@QCAT_ROOT@/root/tmp/claude-0/scratch', 'DATA': self.home + '/data'}
        exe = self.code + ('/win/protosim.exe' if os.name == 'nt' else '/bin/protosim')
        self.engine = exe
        self.J = self.home + '/jobs'
        for d in ('queue', 'running', 'done', 'failed', 'logs'):
            os.makedirs(self.J + '/' + d, exist_ok=True)
        os.makedirs(self.home + '/data', exist_ok=True)
        self.lock = threading.Lock()
        self.active = {}
        self.n_done = self.n_failed = 0
        self.t0 = time.time()

    def claim(self):
        for f in sorted(glob.glob(self.J + '/queue/*.json')):
            name = os.path.basename(f)
            dst = self.J + '/running/' + self.host + '__' + name
            try:
                os.rename(f, dst)
                return dst, name
            except OSError:
                continue
        return None, None

    def run_job(self, path, name):
        log = self.J + '/logs/' + name[:-5] + '.' + self.host + '.log'
        t0 = time.time()
        ok = True
        try:
            job = json.load(open(path))
            cwd = subst(job.get('cwd', '{PROTOSIM}'), self.M)
            env = dict(os.environ)
            env['PYTHONIOENCODING'] = 'utf-8'
            with open(log, 'w', encoding='utf-8') as L:
                for step in job['steps']:
                    argv = [subst(a, self.M) for a in step]
                    if argv[0] not in ALLOWED:
                        raise RuntimeError('step not allowed: ' + argv[0])
                    if argv[0] == 'python':
                        argv[0] = sys.executable
                    elif argv[0] == 'protosim':
                        argv[0] = self.engine
                    else:
                        argv = [sys.executable, os.path.abspath(__file__), 'tool'] + argv[1:]
                    L.write('$ ' + ' '.join(argv) + '\n'); L.flush()
                    out = None
                    if len(argv) >= 3 and argv[-2] == '>':          # redirect stdout to a file
                        out = argv[-1]; argv = argv[:-2]
                    if out:
                        with open(out, 'w', encoding='utf-8') as O:
                            r = subprocess.run(argv, cwd=cwd, env=env, stdout=O, stderr=L)
                    else:
                        r = subprocess.run(argv, cwd=cwd, env=env, stdout=L, stderr=subprocess.STDOUT)
                    if r.returncode != 0:
                        L.write('exit code %d\n' % r.returncode)
                        ok = False
                        break
        except Exception as e:
            ok = False
            with open(log, 'a', encoding='utf-8') as L:
                L.write('worker error: %r\n' % (e,))
        res = {'id': name[:-5], 'host': self.host, 'ok': ok, 'seconds': round(time.time() - t0, 1), 'finished': time.strftime('%Y-%m-%d %H:%M:%S')}
        dst = self.J + ('/done/' if ok else '/failed/') + name
        try:
            os.replace(path, dst)
            json.dump(res, open(dst[:-5] + '.result.json', 'w'))
        except OSError:
            pass
        with self.lock:
            self.active.pop(name, None)
            if ok:
                self.n_done += 1
            else:
                self.n_failed += 1

    def heartbeat(self):
        with self.lock:
            hb = {'host': self.host, 'time': time.strftime('%Y-%m-%d %H:%M:%S'), 'threads': self.threads,
                  'active': sorted(self.active), 'done': self.n_done, 'failed': self.n_failed,
                  'uptime_s': int(time.time() - self.t0), 'python': sys.version.split()[0], 'cpu_count': os.cpu_count()}
        try:
            json.dump(hb, open(self.J + '/worker_' + self.host + '.json', 'w'), indent=1)
        except OSError:
            pass

    def loop(self):
        last_hb = 0
        idle_since = None
        while True:
            stop = os.path.exists(self.J + '/STOP')
            with self.lock:
                n_active = len(self.active)
            if not stop and n_active < self.threads:
                path, name = self.claim()
                if path:
                    with self.lock:
                        self.active[name] = time.time()
                    threading.Thread(target=self.run_job, args=(path, name), daemon=True).start()
                    continue
            if stop and n_active == 0:
                self.heartbeat()
                print('STOP file found, exiting')
                return
            if self.idle_exit > 0 and n_active == 0:
                idle_since = idle_since or time.time()
                if time.time() - idle_since > self.idle_exit:
                    self.heartbeat()
                    print('queue empty for %d s, exiting' % self.idle_exit, flush=True)
                    return
            else:
                idle_since = None
            if time.time() - last_hb > 30:
                self.heartbeat(); last_hb = time.time()
            time.sleep(2)


def main():
    if len(sys.argv) > 1 and sys.argv[1] == 'tool':
        tool(sys.argv[2:]); return
    ap = argparse.ArgumentParser()
    ap.add_argument('mode', choices=['run'])
    ap.add_argument('--home', required=True)
    ap.add_argument('--code', required=True)
    ap.add_argument('--threads', type=int, default=max(1, (os.cpu_count() or 2) - 1))
    ap.add_argument('--idle-exit', type=int, default=0, help='exit after this many seconds with nothing to run (0 = never)')
    a = ap.parse_args()
    w = Worker(a.home, a.code, a.threads, a.idle_exit)
    print('qcat worker on', w.host, 'threads', w.threads, 'home', w.home, 'code', w.code, flush=True)
    w.loop()


if __name__ == '__main__':
    main()
