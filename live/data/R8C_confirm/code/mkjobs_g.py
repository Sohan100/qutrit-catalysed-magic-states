"""R8C job writer for chunks without the D stage (grow:ZM+C and its volumes do not use D): mkjobs_c.chunk without the
r2i_d step and with hist8g.py in place of hist8.py.  Job name <t0>_R8C_<base>_<p>_s<seed>_noD.
    python mkjobs_g.py <outdir> <base> <noise> <p> <seed> <shots> [--t0 epoch]"""
import sys, os, json, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mkjobs_c as M
a = sys.argv[1:]
t0 = int(time.time())
if '--t0' in a:
    i = a.index('--t0'); t0 = int(a[i + 1]); a = a[:i] + a[i + 2:]
outdir, base, noise, p, seed, shots = a[0], a[1], a[2], a[3], int(a[4]), int(a[5])
name, st = M.chunk(base, noise, p, seed, shots)
st = [s for s in st if not any('r2i_d.py' in x for x in s)]
st = [[x.replace('/R8C_confirm/code/hist8.py', '/R8C_confirm/code/hist8g.py') for x in s] for s in st]
assert sum('hist8g.py' in x for s in st for x in s) == 1 and not any('r2i_d' in x for s in st for x in s)
jid = '%d_R8C_%s_noD' % (t0, name)
os.makedirs(outdir, exist_ok=True)
json.dump({'id': jid, 'cwd': '{PROTOSIM}', 'steps': st}, open(os.path.join(outdir, jid + '.json'), 'w'), indent=1)
print(jid)
