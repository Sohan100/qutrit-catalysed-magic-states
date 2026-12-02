"""R5F: check (and with --fix, repair) the cp sources of queued reuse jobs.
   python3 chk_jobs.py <pattern> [--fix] [--failed]
A cp source of the form <stem>.jsonl.q<q>.npz that does not exist is replaced by the one file that matches
<stem>.jsonl.q*.npz (R2I wrote q1.4e-5 and q9e-5, R5C's writer formats q as 1.4e-05 and 9e-05). The destination
gets the same basename. A fixed job keeps its file name: the original moves to R5F_fix/orig_jobs, the fixed file
is written to R5F_fix/fixed_jobs and renamed into jobs/queue."""
import glob, json, os, shutil, sys
H = os.path.expanduser('~/mnt/qcat')
DATA = H + '/studies'
Q = H + '/jobs/queue'
R5F = DATA + '/R5F_fix'
pat = sys.argv[1]
fix = '--fix' in sys.argv
def loc(s):
    return s.replace('{DATA}', DATA).replace('{HOME}', H)
files = sorted(glob.glob(Q + '/' + pat))
nbad = nfix = 0
for f in files:
    name = os.path.basename(f)
    try:
        job = json.load(open(f))
    except Exception as e:
        print('READ FAIL', name, e); continue
    changed = False
    missing = []
    for st in job['steps']:
        if st[0] == 'tool' and st[1] == 'cp':
            src = st[2]
            if os.path.exists(loc(src)):
                continue
            if '.jsonl.q' in src and src.endswith('.npz'):
                stem = src[:src.index('.jsonl.q')]
                c = sorted(glob.glob(loc(stem) + '.jsonl.q*.npz'))
                if len(c) == 1:
                    bn = os.path.basename(c[0])
                    st[2] = os.path.dirname(src) + '/' + bn
                    st[3] = os.path.dirname(st[3]) + '/' + bn
                    changed = True
                    continue
            missing.append(src)
        if st[0] == 'python':
            for a in st[1:]:
                for part in a.split('::'):
                    if part.startswith('{DATA}') and (part.endswith('.py') or part.endswith('.pir')) and not os.path.exists(loc(part)):
                        missing.append(part)
    if missing:
        nbad += 1
        print('MISSING', name, missing)
    if changed and fix and not missing:
        open(R5F + '/fixed_jobs/' + name, 'w').write(json.dumps(job))
        try:
            os.rename(f, R5F + '/orig_jobs/' + name)
        except OSError as e:
            print('CLAIMED BY WORKER?', name, e); continue
        shutil.copyfile(R5F + '/fixed_jobs/' + name, Q + '/' + name[:-5] + '.tmp')
        os.rename(Q + '/' + name[:-5] + '.tmp', Q + '/' + name)
        nfix += 1
        print('FIXED', name)
    elif changed:
        print('WOULD FIX', name)
    elif not missing:
        print('OK', name)
print('files', len(files), 'bad', nbad, 'fixed', nfix)
