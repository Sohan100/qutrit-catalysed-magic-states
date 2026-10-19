"""R2K laptop stub: wait for code/GO (up to 3 h), then run code/krun.py main(argv) in this process.
    python kstub.py <krun args...>"""
import os, sys, time, runpy
HERE = os.path.dirname(os.path.abspath(__file__))
go = os.path.join(HERE, 'GO')
t0 = time.time()
while not os.path.exists(go):
    if time.time() - t0 > 3 * 3600:
        raise SystemExit('R2K stub: GO never appeared')
    time.sleep(30)
sys.argv = [os.path.join(HERE, 'krun.py')] + sys.argv[1:]
sys.path.insert(0, HERE)
runpy.run_path(os.path.join(HERE, 'krun.py'), run_name='__main__')
