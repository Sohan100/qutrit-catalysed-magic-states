"""Run R5C's exact-T cultivation sampler (GSJ's cultivation, run_cult.py) with GSJ's source on the path, as the queue
worker's python step. Arguments go to run_cult.py unchanged, for example:
    python cultrun.py --noise SI1000 --d1 3 --p 0.001 --seed 160001 --shots 100000000000 --max_seconds 3300 --out_dir DIR
The handoff keeps GSJ's modules (cultiv, gen, latte) in studies/R8C_confirm/cultsrc/gsj/src (HANDOFF.md, GSJ_SRC).
"""
import os, runpy, sys
BASE = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..', '..'))
SRC = BASE + '/studies/R5C_campaign/cult/cult/src'
sys.path[:0] = [SRC, BASE + '/studies/R8C_confirm/cultsrc/gsj/src']
os.chdir(SRC)
sys.argv = [SRC + '/run_cult.py'] + sys.argv[1:]
runpy.run_path(SRC + '/run_cult.py', run_name='__main__')
