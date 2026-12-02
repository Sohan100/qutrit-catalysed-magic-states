"""Tiny local work queue for the baseline runs (not BASE/jobs).

  python worker.py queue.txt      pops the first non-comment line of queue.txt (under a file lock), runs it with
                                  the shell, logs to logs/worker_done.txt, repeats until the queue is empty or
                                  queue.txt.stop exists.  Several workers may share one queue.
"""
import sys
sys.dont_write_bytecode = True
import fcntl
import os
import socket
import subprocess
import time

Q = os.path.abspath(sys.argv[1])
HERE = os.path.dirname(os.path.abspath(__file__))
DONE = os.path.join(HERE, 'logs', 'worker_done.txt')


def pop():
    with open(Q + '.lock', 'w') as lk:
        fcntl.flock(lk, fcntl.LOCK_EX)
        lines = [l for l in open(Q).read().splitlines() if l.strip() and not l.lstrip().startswith('#')]
        if not lines:
            return None
        with open(Q, 'w') as f:
            f.write(''.join(l + '\n' for l in lines[1:]))
        return lines[0]


while not os.path.exists(Q + '.stop'):
    cmd = pop()
    if cmd is None:
        break
    t0 = time.time()
    with open(DONE, 'a') as f:
        f.write('%s %s pid=%d START %s\n' % (time.strftime('%F %T'), socket.gethostname(), os.getpid(), cmd))
    r = subprocess.run(cmd, shell=True, cwd=HERE)
    with open(DONE, 'a') as f:
        f.write('%s %s pid=%d END rc=%d %.0fs %s\n' % (time.strftime('%F %T'), socket.gethostname(), os.getpid(),
                                                      r.returncode, time.time() - t0, cmd))
