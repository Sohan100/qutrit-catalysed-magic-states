"""R10A2 job writer (laptop worker jobs, SI1000 at p = 1e-3, global-rule PIRs in {DATA}/R10A_si1000g/pir), stack10 code.
  census <base> <rows> [<var>]          single-fault census of the rx circuit through the stack (t60t, C, off2d growth into
                                        11x11 with zero growth noise, growth variant <var>), out/cen_<base>[_<var>]/census.json
  chunk  <base> <seed> <shots> [<var>,...]  held-out chunk: engine, t60t, C, then one growth per variant into 11x11
                                        (variant '' = R7D's off2d, 'p1' = off2d after one noisy 7x7 round), out/<base>_g11/
                                        and out/<base>_g11<var>/ for the variants
  growth <base> <seed> <var>            growth variant only, on an existing chunk of out/<base>_g11
Writes <outdir>/<epoch>_R10A_<name>.json.   python mkjobs10b.py <outdir> <kind> ... [--t0 epoch]"""
import json, sys, time, os
DATA = '{DATA}'
R = DATA + '/R10A_si1000g'
R7 = DATA + '/R7D_design'
ST = R + '/code/stack10'
q = '1.4e-05'
z = 'SI1000'
VARS = {'': {}, 'p1': {'pre_rounds': 1}, 'p2': {'pre_rounds': 2}, 'f': {}, 'p1f': {'pre_rounds': 1}, 'fxz': {}}
VQR = {'': 0, 'p1': 97, 'p2': 194, 'f': 0, 'p1f': 97, 'fxz': 0}
FLIP = ('f', 'p1f')        # variants decoded with the single-flip hand-over enumeration (STACK_FLIP1=1)


def py(*a):
    return ['python'] + list(a)


def rx(base, pd):
    return py(DATA + '/R2I_compact/code/rt_outer.py', '%s/pir/%s_%s_0.001' % (R, base, z), '%s/%srx_%s_0.001' % (pd, base, z))


def genv(var, zero=False):
    e = ['STACK_GROWTH=off2d', 'STACK_GROWTH_D=11']
    if VARS[var]:
        e.append('STACK_GROWTH_KW=' + json.dumps(VARS[var], separators=(',', ':')))
    if var == 'fxz':
        e.append('STACK_FLIP1=1')     # single flips in both sectors
    elif var in FLIP:
        e.append('STACK_FLIP1=x')     # single-flip hand-over enumeration in the X sector (the Z sector gained nothing)
    if zero:
        e += ['R2I_ZERO_NOISE=1', 'G3BLOCK=4000']
    return e


def census(base, rows, var=''):
    W = '%s/out/cen_%s%s' % (R, base, ('_' + var) if var else '')
    pir = '%s/%srx_%s_0.001.pir' % (W, base, z)
    tag = '%s/%srx.%s.0.001.s0' % (W, base, z)
    st = [['tool', 'mkdir', W], rx(base, W),
          ['protosim', pir, 'single', 'samples=2', 'dump=1', 'out=' + W + '/raw.jsonl', '>', W + '/single.json'],
          py(R7 + '/code/conv_single.py', W + '/raw.jsonl', tag),
          py('{SCRATCH}/t60t.py', pir, tag + '.jsonl', str(rows), 'layers', q, 'q' + q, '>', tag + '.t60t.log'),
          py(ST + '/stage.py', 'pass', tag, pir, q, base + 'rx', z),
          py(*([ST + '/envrun.py'] + genv(var, zero=True) + [ST + '/stage.py', 'growth', tag, pir, q, base + 'rx', z, 'p=0.001'])),
          py(R7 + '/code/census_check.py', tag, z, '>', W + '/census.json'),
          ['tool', 'gz', tag + '.jsonl'], ['tool', 'gz', W + '/raw.jsonl']]
    return 'cen_' + base + (('_' + var) if var else ''), st


def chunk(base, seed, shots, variants=('',)):
    W = '%s/out/%s_g11' % (R, base)
    pd = '%s/pir_s%d' % (W, seed)
    pir = '%s/%srx_%s_0.001.pir' % (pd, base, z)
    tag = '%s/%srx.%s.0.001.s%d' % (W, base, z, seed)
    st = [['tool', 'mkdir', W], ['tool', 'mkdir', pd], rx(base, pd),
          ['protosim', pir, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + tag + '.jsonl', '>', tag + '.engine.json'],
          py('{SCRATCH}/t60t.py', pir, tag + '.jsonl', str(shots), 'layers', q, 'q' + q, '>', tag + '.t60t.log'),
          py(ST + '/stage.py', 'pass', tag, pir, q, base + 'rx', z)]
    for var in variants:
        st += growth_steps(base, seed, var, W, pir, tag)
    st.append(['tool', 'gz', tag + '.jsonl'])
    return '%s_g11%s_s%d' % (base, ''.join(variants), seed), st


def growth_steps(base, seed, var, W, pir, tag):
    if not var:
        return [py(*([ST + '/envrun.py'] + genv('') + [ST + '/stage.py', 'growth', tag, pir, q, base + 'rx', z, 'p=0.001']))]
    Wv = W + var
    return [['tool', 'mkdir', Wv],
            py(*([ST + '/envrun.py'] + genv(var) + [ST + '/stage.py', 'growth', tag + '::' + Wv + '/' + os.path.basename(tag), pir, q,
                                                     base + 'rx', z, 'p=0.001']))]


if __name__ == '__main__':
    outdir, kind = sys.argv[1], sys.argv[2]
    a = sys.argv[3:]
    t0 = int(time.time())
    if '--t0' in a:
        i = a.index('--t0'); t0 = int(a[i + 1]); a = a[:i] + a[i + 2:]
    if kind == 'cengrowth':
        # growth variant on an existing census (out/cen_<base>): zero-noise growth into a variant dir, then the census check
        base, var = a[0], a[1]
        W = '%s/out/cen_%s' % (R, base); Wv = W + '_' + var
        pir = '%s/%srx_%s_0.001.pir' % (W, base, z); tag = '%s/%srx.%s.0.001.s0' % (W, base, z); tv = '%s/%s' % (Wv, os.path.basename(tag))
        steps = [['tool', 'mkdir', Wv],
                 py(*([ST + '/envrun.py'] + genv(var, zero=True) + [ST + '/stage.py', 'growth', tag + '::' + tv, pir, q, base + 'rx', z, 'p=0.001'])),
                 py(R + '/code/census_check10.py', tag, tv, z, '>', Wv + '/census.json')]
        name = 'cen_%s_%s' % (base, var)
    elif kind == 'census':
        name, steps = census(a[0], int(a[1]), a[2] if len(a) > 2 else '')
    elif kind == 'growth':
        base, seed, var = a[0], int(a[1]), a[2]
        W = '%s/out/%s_g11' % (R, base)
        pir = '%s/pir_s%d/%srx_%s_0.001.pir' % (W, seed, base, z)
        tag = '%s/%srx.%s.0.001.s%d' % (W, base, z, seed)
        name, steps = '%s_g11%s_s%d' % (base, var, seed), growth_steps(base, seed, var, W, pir, tag)
    else:
        name, steps = chunk(a[0], int(a[1]), int(a[2]), tuple(a[3].split(',')) if len(a) > 3 else ('',))
    jid = '%d_R10A_%s' % (t0, name)
    os.makedirs(outdir, exist_ok=True)
    json.dump({'id': jid, 'cwd': '{PROTOSIM}', 'steps': steps}, open(os.path.join(outdir, jid + '.json'), 'w'), indent=1)
    print(jid)
