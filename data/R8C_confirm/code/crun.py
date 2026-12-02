"""R8C3 cloud runner: run a laptop worker job JSON in the cloud with cloud placeholders.  Step kinds python, protosim,
tool (mkdir, gz, cp, mv) as in @QCAT_ROOT@/worker.py.  Writes <log> with per-step times, exits 1 on the first failed step.
    python3 crun.py <job.json> <log>"""
import sys, os, json, time, subprocess, gzip, shutil
M = {'DATA': '@QCAT_ROOT@/data', 'SCRATCH': '@QCAT_ROOT@/root/tmp/claude-0/scratch', 'PROTOSIM': '@QCAT_ROOT@/root/home/claude/work/protosim'}
ENGINE = '@QCAT_ROOT@/root/home/claude/work/protosim/engine/protosim'
def subst(s):
    for k, v in M.items():
        s = s.replace('{' + k + '}', v)
    return s
job = json.load(open(sys.argv[1])); logf = sys.argv[2]
cwd = subst(job.get('cwd', '{PROTOSIM}'))
with open(logf, 'a') as L:
    L.write('job %s start %s\n' % (job['id'], time.strftime('%H:%M:%S'))); L.flush()
    for step in job['steps']:
        argv = [subst(a) for a in step]; t0 = time.time()
        L.write('$ ' + ' '.join(argv)[:300] + '\n'); L.flush()
        if argv[0] == 'tool':
            c, r = argv[1], argv[2:]
            if c == 'mkdir': os.makedirs(r[0], exist_ok=True)
            elif c == 'gz':
                with open(r[0], 'rb') as f, gzip.open(r[0] + '.gz', 'wb', compresslevel=1) as g: shutil.copyfileobj(f, g, 1 << 22)
                os.remove(r[0])
            elif c == 'cp': shutil.copyfile(r[0], r[1])
            elif c == 'mv': os.replace(r[0], r[1])
            else: raise SystemExit('unknown tool ' + c)
            continue
        argv[0] = {'python': sys.executable, 'protosim': ENGINE}[argv[0]]
        out = None
        if len(argv) >= 3 and argv[-2] == '>':
            out = argv[-1]; argv = argv[:-2]
        if out:
            with open(out, 'w') as O:
                rc = subprocess.run(argv, cwd=cwd, stdout=O, stderr=L).returncode
        else:
            rc = subprocess.run(argv, cwd=cwd, stdout=L, stderr=subprocess.STDOUT).returncode
        L.write('  rc %d, %.0f s\n' % (rc, time.time() - t0)); L.flush()
        if rc != 0:
            L.write('FAILED\n'); sys.exit(1)
    L.write('job %s done %s\n' % (job['id'], time.strftime('%H:%M:%S')))
