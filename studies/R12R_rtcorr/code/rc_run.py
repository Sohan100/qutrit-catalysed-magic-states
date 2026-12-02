"""R12R: run a pipeline script with the RC patches.  python3 rc_run.py <script.py> [args ...]"""
import sys, os, runpy
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import rcpatch  # noqa: F401
script = sys.argv[1]
sys.argv = sys.argv[1:]
sys.path.insert(0, os.path.dirname(os.path.abspath(script)))
runpy.run_path(script, run_name='__main__')
