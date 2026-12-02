"""Edit queue.txt under the worker lock.  python qedit.py queue.txt edits.py  (edits.py defines f(lines)->lines)"""
import sys
sys.dont_write_bytecode = True
import fcntl
import runpy

Q = sys.argv[1]
f = runpy.run_path(sys.argv[2])['f']
with open(Q + '.lock', 'w') as lk:
    fcntl.flock(lk, fcntl.LOCK_EX)
    lines = open(Q).read().splitlines()
    new = f(lines)
    with open(Q, 'w') as fh:
        fh.write(''.join(l + '\n' for l in new))
print('\n'.join(new))
