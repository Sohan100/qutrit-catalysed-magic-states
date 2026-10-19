"""Install the qcat package at a new root: rewrite every absolute path of the cloud layout.

    python install.py ROOT          ROOT: a path without spaces, e.g. C:/qcat/root or /home/me/qcat/root

The package already lies under ROOT (root/home/claude/work/... and root/tmp/claude-0/scratch/...). Every text file
that names /home/claude/work or /tmp/claude-0/scratch gets ROOT prepended to those prefixes. Run it once.
"""
import os, sys
root = sys.argv[1].replace('\\', '/').rstrip('/')
assert ' ' not in root, 'the root must not contain spaces'
TEXT = ('.py', '.sh', '.json', '.pir', '.md', '.txt', '.stim')
pairs = [('/home/claude/work', root + '/home/claude/work'), ('/tmp/claude-0/scratch', root + '/tmp/claude-0/scratch')]
n = 0
for dp, dn, fn in os.walk(root):
    for f in fn:
        if not f.endswith(TEXT):
            continue
        p = os.path.join(dp, f)
        try:
            s = open(p, encoding='utf-8').read()
        except Exception:
            continue
        if root + '/home/claude/work' in s or root + '/tmp/claude-0/scratch' in s:
            continue                                    # already installed
        t = s
        for a, b in pairs:
            t = t.replace(a, b)
        if t != s:
            open(p, 'w', encoding='utf-8', newline='\n').write(t)
            n += 1
print('rewrote', n, 'files under', root)
