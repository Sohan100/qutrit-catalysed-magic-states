"""Fill the path tokens of a run tree in place: @QCAT_ROOT@ becomes the run tree's absolute path and @QCAT_ARCHIVE@
the archive folder. scripts/install.sh calls this after copying the repository's files; run it by hand only on a run
tree, never on the repository itself.
    python scripts/fill_paths.py <run dir> <archive dir> <file list>
The file list names the copied files, one path per line, relative to the run dir. Binary files are left alone."""
import os, sys

run, archive, listing = os.path.abspath(sys.argv[1]), os.path.abspath(sys.argv[2]), sys.argv[3]
if os.path.isdir(os.path.join(run, '.git')):
    sys.exit('refusing to fill paths in a git checkout: %s' % run)
n = 0
for rel in open(listing, encoding='utf-8').read().split('\n'):
    if not rel:
        continue
    p = os.path.join(run, rel)
    try:
        b = open(p, 'rb').read()
    except OSError:
        continue
    if b'@QCAT_' not in b:
        continue
    try:
        t = b.decode('utf-8')
    except UnicodeDecodeError:
        continue
    t = t.replace('@QCAT_ROOT@', run).replace('@QCAT_ARCHIVE@', archive)
    with open(p, 'w', encoding='utf-8', newline='') as fh:
        fh.write(t)
    n += 1
print('filled paths in %d files (root %s, archive %s)' % (n, run, archive))
