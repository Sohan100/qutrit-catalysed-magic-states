import os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
pir, p, tdir = sys.argv[1], float(sys.argv[2]), sys.argv[3]
os.environ['B_TABLES'] = tdir; os.environ['B_PROD_TABLES'] = tdir; os.environ['HANDOFF_KEEP_TABLES'] = '1'
import jointdec, hredecode
import post.slicedec
post.slicedec.SliceDecoder.tables = jointdec.MSliceDecoder.tables
t0 = time.time()
R = hredecode.ReDecoder(pir, p)
print('ReDecoder tables %.0fs' % (time.time() - t0))
