"""Run a python script with extra environment variables (agent R5H, for worker jobs):
    python envrun.py KEY=VAL [KEY=VAL ...] -- <script.py> [args ...]"""
import os, sys, runpy
a = sys.argv[1:]
k = a.index('--')
for kv in a[:k]:
    key, val = kv.split('=', 1)
    os.environ[key] = val
sys.argv = a[k + 1:]
sys.path.insert(0, os.path.dirname(os.path.abspath(sys.argv[0])))
runpy.run_path(sys.argv[0], run_name='__main__')
