"""R8C3 job writer for R10A2's SI1000 design (pass unchanged, flip1-X growth decoder) at other p, global-rule PIRs in
R8C_confirm/pir10, stack10 code copied to R8C_confirm/code10 (R10A2's code is only read).  Chunk: rx circuit, engine,
t60t, C, growth into 11x11 with STACK_FLIP1=x, points, hist10 summary.  Outputs out10/<base>_<p>_g11/.
    python3 mkjobs10c.py <outdir> <base> <p> <seed> <shots>     (job JSON in the laptop worker format, for crun.py)"""
import sys, os, json, time
DATA = '{DATA}'
R = DATA + '/R8C_confirm'
ST = R + '/code10/stack10'
Q = {'0.0005': '7e-06', '0.001': '1.4e-05', '0.002': '9e-05'}     # R4V QTAB, SI1000 family (dev17l), as R8C and R10A
z = 'SI1000'
outdir, base, p, seed, shots = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
q = Q[p]
W = '%s/out10/%s_%s_g11' % (R, base, p)
pd = '%s/pir_s%d' % (W, seed)
pir = '%s/%srx_%s_%s.pir' % (pd, base, z, p)
tag = '%s/%srx.%s.%s.s%d' % (W, base, z, p, seed)
py = lambda *a: ['python'] + list(a)
env = [ST + '/envrun.py', 'PYTHONDONTWRITEBYTECODE=1']
st = [['tool', 'mkdir', W], ['tool', 'mkdir', pd],
      py(DATA + '/R2I_compact/code/rt_outer.py', '%s/pir10/%s_%s_%s' % (R, base, z, p), pir[:-4]),
      ['protosim', pir, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + tag + '.jsonl', '>', tag + '.engine.json'],
      py('{SCRATCH}/t60t.py', pir, tag + '.jsonl', str(shots), 'layers', q, 'q' + q, '>', tag + '.t60t.log'),
      py(*(env + [ST + '/stage.py', 'pass', tag, pir, q, base + 'rx', z])),
      py(*(env + ['STACK_GROWTH=off2d', 'STACK_GROWTH_D=11', 'STACK_FLIP1=x', ST + '/stage.py', 'growth', tag, pir, q, base + 'rx', z,
                  'p=' + p])),
      ['tool', 'gz', tag + '.jsonl'],
      py(*(env + ['STACK_GROWTH_D=11', ST + '/points.py', 'compact', '%s/points_%s_s%d.json' % (W, base, seed), tag])),
      py(*(env + ['STACK_GROWTH_D=11', R + '/code10/hist10.py', '%s/hist_%s_%s_s%d.json' % (W, base, p, seed), tag]))]
jid = '%d_R8C_%s_%s_s%d_fx' % (int(time.time()), base, p.replace('0.', 'p'), seed)
os.makedirs(outdir, exist_ok=True)
json.dump({'id': jid, 'cwd': '{PROTOSIM}', 'steps': st}, open(os.path.join(outdir, jid + '.json'), 'w'), indent=1)
print(jid)
