"""R10A job writer (laptop worker jobs, SI1000 at p = 1e-3, global-rule PIRs in {DATA}/R10A_si1000g/pir).  Kinds:
  census <base> <rows>                 single-fault census of the rx circuit through the stack (t60t, C, off2d growth into
                                       11x11 with zero growth noise), census.json in out/cen_<base>/
  chunk  <base> <seed> <shots> [D]     held-out chunk grown into a DxD code (default 11): engine, t60t, C, growth, points
  quick  <base> <seed> <shots>         pass-level chunk (engine, t60t, C), out/<base>_q/
Writes <outdir>/<epoch>_R10A_<name>.json.   python mkjobs10.py <outdir> <kind> ... [--t0 epoch]"""
import json, sys, time, os
DATA = '{DATA}'
R = DATA + '/R10A_si1000g'
R7 = DATA + '/R7D_design'
ST = R7 + '/code/stack7'
q = '1.4e-05'
z = 'SI1000'


def py(*a):
    return ['python'] + list(a)


def rx(base, pd):
    return py(DATA + '/R2I_compact/code/rt_outer.py', '%s/pir/%s_%s_0.001' % (R, base, z), '%s/%srx_%s_0.001' % (pd, base, z))


def census(base, rows):
    W = '%s/out/cen_%s' % (R, base)
    pir = '%s/%srx_%s_0.001.pir' % (W, base, z)
    tag = '%s/%srx.%s.0.001.s0' % (W, base, z)
    st = [['tool', 'mkdir', W], rx(base, W),
          ['protosim', pir, 'single', 'samples=2', 'dump=1', 'out=' + W + '/raw.jsonl', '>', W + '/single.json'],
          py(R7 + '/code/conv_single.py', W + '/raw.jsonl', tag),
          py('{SCRATCH}/t60t.py', pir, tag + '.jsonl', str(rows), 'layers', q, 'q' + q, '>', tag + '.t60t.log'),
          py(ST + '/stage.py', 'pass', tag, pir, q, base + 'rx', z),
          py(ST + '/envrun.py', 'STACK_GROWTH=off2d', 'STACK_GROWTH_D=11', 'R2I_ZERO_NOISE=1', 'G3BLOCK=4000', ST + '/stage.py',
             'growth', tag, pir, q, base + 'rx', z, 'p=0.001'),
          py(R7 + '/code/census_check.py', tag, z, '>', W + '/census.json'),
          ['tool', 'gz', tag + '.jsonl'], ['tool', 'gz', W + '/raw.jsonl']]
    return 'cen_' + base, st


def chunk(base, seed, shots, D=11, quick=False):
    W = '%s/out/%s_%s' % (R, base, 'q' if quick else 'g%d' % D)
    pd = '%s/pir_s%d' % (W, seed)
    pir = '%s/%srx_%s_0.001.pir' % (pd, base, z)
    tag = '%s/%srx.%s.0.001.s%d' % (W, base, z, seed)
    st = [['tool', 'mkdir', W], ['tool', 'mkdir', pd], rx(base, pd),
          ['protosim', pir, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + tag + '.jsonl', '>', tag + '.engine.json'],
          py('{SCRATCH}/t60t.py', pir, tag + '.jsonl', str(shots), 'layers', q, 'q' + q, '>', tag + '.t60t.log'),
          py(ST + '/stage.py', 'pass', tag, pir, q, base + 'rx', z)]
    if not quick:
        st.append(py(ST + '/envrun.py', 'STACK_GROWTH=off2d', 'STACK_GROWTH_D=%d' % D, ST + '/stage.py', 'growth', tag, pir, q,
                     base + 'rx', z, 'p=0.001'))
    st.append(['tool', 'gz', tag + '.jsonl'])
    if not quick:
        st.append(py(ST + '/envrun.py', 'STACK_GROWTH_D=%d' % D, ST + '/points.py', 'compact', '%s/points_%s_s%d.json' % (W, base, seed), tag))
    return '%s_%s_s%d' % (base, 'q' if quick else 'g%d' % D, seed), st


if __name__ == '__main__':
    outdir, kind = sys.argv[1], sys.argv[2]
    a = sys.argv[3:]
    t0 = int(time.time())
    if '--t0' in a:
        i = a.index('--t0'); t0 = int(a[i + 1]); a = a[:i] + a[i + 2:]
    if kind == 'census':
        name, steps = census(a[0], int(a[1]))
    elif kind == 'quick':
        name, steps = chunk(a[0], int(a[1]), int(a[2]), quick=True)
    else:
        name, steps = chunk(a[0], int(a[1]), int(a[2]), *(int(x) for x in a[3:4]))
    jid = '%d_R10A_%s' % (t0, name)
    os.makedirs(outdir, exist_ok=True)
    json.dump({'id': jid, 'cwd': '{PROTOSIM}', 'steps': steps}, open(os.path.join(outdir, jid + '.json'), 'w'), indent=1)
    print(jid)
