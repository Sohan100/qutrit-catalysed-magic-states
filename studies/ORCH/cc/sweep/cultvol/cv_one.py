"""Run R7V's volume sampler (studies/R7V_cultvol/code/run_cult_vol.py) with GSJ's source on the path, like sweep/cultrun.py."""
import os, runpy, sys
BASE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..', '..'))
SRC = BASE + '/studies/R5C_campaign/cult/cult/src'
sys.path[:0] = [SRC, BASE + '/studies/R8C_confirm/cultsrc/gsj/src']
os.chdir(SRC)
RUN = BASE + '/studies/R7V_cultvol/code/run_cult_vol.py'
sys.argv = [RUN] + sys.argv[1:]
runpy.run_path(RUN, run_name='__main__')
