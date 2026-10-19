import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import hsim, jointdec
pir, q, tdir = sys.argv[1], float(sys.argv[2]), sys.argv[3]
t0 = time.time()
H = hsim.Handoff(pir, os.path.join(os.path.dirname(tdir), 'sbx_circ'), verbose=False)
print('H %.0fs' % (time.time() - t0), flush=True)
J = jointdec.JointModel(pir, H, q, tdir, verbose=True)
print('J %.0fs' % (time.time() - t0), flush=True)
