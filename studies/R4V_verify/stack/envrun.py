"""R4V: run a python script with extra environment variables (worker jobs cannot set env vars themselves).
    python envrun.py NAME=VALUE [NAME=VALUE ...] <script.py> [args ...]"""
import os, runpy, sys
args = sys.argv[1:]
while args and '=' in args[0] and not args[0].endswith('.py'):
    k, v = args.pop(0).split('=', 1)
    os.environ[k] = v
sys.argv = args
sys.path.insert(0, os.path.dirname(os.path.abspath(args[0])))
runpy.run_path(args[0], run_name='__main__')
