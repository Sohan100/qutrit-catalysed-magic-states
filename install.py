"""Install the qcat package at a new root: rewrite every absolute path of the cloud layout.

    python install.py ROOT          ROOT: a path without spaces, e.g. @QCAT_ROOT@/root or /home/me/qcat/root

The package already lies under ROOT (root/home/claude/work/... and root/tmp/claude-0/scratch/...). Every text file
that names @QCAT_ROOT@/root/home/claude/work or @QCAT_ROOT@/root/tmp/claude-0/scratch gets ROOT prepended to those prefixes. Run it once.
"""
import os, sys
root = sys.argv[1].replace('\\', '/').rstrip('/')
assert ' ' not in root, 'the root must not contain spaces'
TEXT = ('.py', '.sh', '.json', '.pir', '.md', '.txt', '.stim')
pairs = [('@QCAT_ROOT@/root/home/claude/work', root + '@QCAT_ROOT@/root/home/claude/work'), ('@QCAT_ROOT@/root/tmp/claude-0/scratch', root + '@QCAT_ROOT@/root/tmp/claude-0/scratch')]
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
        if root + '@QCAT_ROOT@/root/home/claude/work' in s or root + '@QCAT_ROOT@/root/tmp/claude-0/scratch' in s:
            continue                                    # already installed
        t = s
        for a, b in pairs:
            t = t.replace(a, b)
        if t != s:
            open(p, 'w', encoding='utf-8', newline='\n').write(t)
            n += 1
print('rewrote', n, 'files under', root)
