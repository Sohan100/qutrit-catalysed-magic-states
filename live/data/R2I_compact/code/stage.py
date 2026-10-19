# R2I_compact stage dispatcher (agent R2I): runs stage_impl.main(argv) when it exists; never fails the job, so the
# remaining steps (other stages, gz) still run.  Errors go to <tag>.<stage>.err.
import sys, os, traceback, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
stage = sys.argv[1] if len(sys.argv) > 1 else 'none'
tag = sys.argv[2] if len(sys.argv) > 2 else os.path.join(HERE, 'unknown')
if '::' in tag:
    tag = tag.split('::')[1]
    os.makedirs(os.path.dirname(tag), exist_ok=True)
t0 = time.time()
try:
    import stage_impl
    stage_impl.main(sys.argv[1:])
    with open(tag + '.' + stage + '.ok', 'w') as f:
        f.write('%.0f s\n' % (time.time() - t0))
except BaseException:
    with open(tag + '.' + stage + '.err', 'a') as f:
        f.write(time.ctime() + '\n' + traceback.format_exc() + '\n')
sys.exit(0)
