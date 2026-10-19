"""R7D job writer (laptop worker jobs).  Kinds:
  census <base> <noise> <rows>          single-fault census of the rx circuit of pir/<base>_<noise>_0.001 through the stack
  chunk  <base> <noise> <seed> <shots>  held-out chunk: engine, t60t, C (R7D stack copy), off2d growth, D (SD6), points
Writes <outdir>/<epoch>_R7D_<name>.json.   python mkjobs.py <outdir> <kind> ... [--t0 epoch]"""
import json, sys, time, os
DATA = '{DATA}'
R = DATA + '/R7D_design'
ST = R + '/code/stack7'
Q = {'SI1000': '1.4e-05', 'SD6': '9e-05'}


def py(*a):
    return ['python'] + list(a)


def census(base, noise, rows):
    W = '%s/out/cen_%s' % (R, base)
    pir = '%s/%srx_%s_0.001.pir' % (W, base, noise)
    tag = '%s/%srx.%s.0.001.s0' % (W, base, noise)
    q = Q[noise]
    st = [['tool', 'mkdir', W],
          py(DATA + '/R2I_compact/code/rt_outer.py', '%s/pir/%s_%s_0.001' % (R, base, noise), pir[:-4]),
          ['protosim', pir, 'single', 'samples=2', 'dump=1', 'out=' + W + '/raw.jsonl', '>', W + '/single.json'],
          py(R + '/code/conv_single.py', W + '/raw.jsonl', tag),
          py('{SCRATCH}/t60t.py', pir, tag + '.jsonl', str(rows), 'layers', q, 'q' + q, '>', tag + '.t60t.log'),
          py(ST + '/stage.py', 'pass', tag, pir, q, base + 'rx', noise),
          py(ST + '/envrun.py', 'STACK_GROWTH=off2d', 'R2I_ZERO_NOISE=1', 'G3BLOCK=4000', ST + '/stage.py', 'growth', tag, pir, q,
             base + 'rx', noise, 'p=0.001')]
    if noise == 'SD6':
        st.append(py(DATA + '/R4V_verify/code/wrap.py', tag + '.d.log', DATA + '/R4V_verify/code/r2i_d.py', tag, pir, q, '1e-4'))
    st += [py(R + '/code/census_check.py', tag, noise, '>', W + '/census.json'),
           ['tool', 'gz', tag + '.jsonl'], ['tool', 'gz', W + '/raw.jsonl']]
    return 'cen_' + base, st


def chunk(base, noise, seed, shots):
    W = '%s/out/%s' % (R, base)
    pd = '%s/pir_s%d' % (W, seed)
    pir = '%s/%srx_%s_0.001.pir' % (pd, base, noise)
    tag = '%s/%srx.%s.0.001.s%d' % (W, base, noise, seed)
    q = Q[noise]
    st = [['tool', 'mkdir', W], ['tool', 'mkdir', pd],
          py(DATA + '/R2I_compact/code/rt_outer.py', '%s/pir/%s_%s_0.001' % (R, base, noise), pir[:-4]),
          ['protosim', pir, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + tag + '.jsonl', '>', tag + '.engine.json'],
          py('{SCRATCH}/t60t.py', pir, tag + '.jsonl', str(shots), 'layers', q, 'q' + q, '>', tag + '.t60t.log'),
          py(ST + '/stage.py', 'pass', tag, pir, q, base + 'rx', noise),
          py(ST + '/envrun.py', 'STACK_GROWTH=off2d', ST + '/stage.py', 'growth', tag, pir, q, base + 'rx', noise, 'p=0.001')]
    if noise == 'SD6':
        st.append(py(DATA + '/R4V_verify/code/wrap.py', tag + '.d.log', DATA + '/R4V_verify/code/r2i_d.py', tag, pir, q, '1e-4'))
    st += [['tool', 'gz', tag + '.jsonl'], py(ST + '/points.py', 'compact', '%s/points_%s_s%d.json' % (W, base, seed), tag)]
    return '%s_s%d' % (base, seed), st


if __name__ == '__main__':
    outdir, kind = sys.argv[1], sys.argv[2]
    a = sys.argv[3:]
    t0 = int(time.time())
    if '--t0' in a:
        i = a.index('--t0'); t0 = int(a[i + 1]); a = a[:i] + a[i + 2:]
    if kind == 'census':
        name, steps = census(a[0], a[1], int(a[2]))
    else:
        name, steps = chunk(a[0], a[1], int(a[2]), int(a[3]))
    jid = '%d_R7D_%s' % (t0, name)
    os.makedirs(outdir, exist_ok=True)
    json.dump({'id': jid, 'cwd': '{PROTOSIM}', 'steps': steps}, open(os.path.join(outdir, jid + '.json'), 'w'), indent=1)
    print(jid)


def grow(src_dir, stem, pir, dx, noise, D, outname):
    """decode-only growth into a DxD rotated code (off2d placement) on a finished chunk: copy the pass-stage files,
    run the growth stage with STACK_GROWTH_D=D into the R7D out folder, then the points."""
    W = '%s/out/%s' % (R, outname)
    src = '%s/%s' % (src_dir, stem)
    dst = '%s/%s' % (W, stem)
    q = Q[noise]
    st = [['tool', 'mkdir', W]]
    for ext in ('.engine.json', '.jsonl.q%s.npz' % q, '.r2iC.npz', '.r2iV.json') + (('.r2iD.npz',) if noise == 'SD6' else ()):
        st.append(['tool', 'cp', src + ext, dst + ext])
    st += [py(ST + '/envrun.py', 'STACK_GROWTH=off2d', 'STACK_GROWTH_D=%d' % D, ST + '/stage.py', 'growth', src + '::' + dst, pir, q,
              dx, noise, 'p=0.001'),
           py(ST + '/envrun.py', 'STACK_GROWTH_D=%d' % D, ST + '/points.py', 'compact', '%s/points_%s.json' % (W, stem), dst)]
    return 'g%d_%s' % (D, stem.split('.')[0] + '_' + stem.split('.')[-1]), st


def chunk11(base, noise, seed, shots, D=11):
    """held-out chunk of design <base> grown into a DxD code only (STACK_GROWTH_D=D), outputs in out/<base>_g<D>/"""
    W = '%s/out/%s_g%d' % (R, base, D)
    pd = '%s/pir_s%d' % (W, seed)
    pir = '%s/%srx_%s_0.001.pir' % (pd, base, noise)
    tag = '%s/%srx.%s.0.001.s%d' % (W, base, noise, seed)
    q = Q[noise]
    st = [['tool', 'mkdir', W], ['tool', 'mkdir', pd],
          py(DATA + '/R2I_compact/code/rt_outer.py', '%s/pir/%s_%s_0.001' % (R, base, noise), pir[:-4]),
          ['protosim', pir, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + tag + '.jsonl', '>', tag + '.engine.json'],
          py('{SCRATCH}/t60t.py', pir, tag + '.jsonl', str(shots), 'layers', q, 'q' + q, '>', tag + '.t60t.log'),
          py(ST + '/stage.py', 'pass', tag, pir, q, base + 'rx', noise),
          py(ST + '/envrun.py', 'STACK_GROWTH=off2d', 'STACK_GROWTH_D=%d' % D, ST + '/stage.py', 'growth', tag, pir, q, base + 'rx',
             noise, 'p=0.001')]
    if noise == 'SD6':
        st.append(py(DATA + '/R4V_verify/code/wrap.py', tag + '.d.log', DATA + '/R4V_verify/code/r2i_d.py', tag, pir, q, '1e-4'))
    st += [['tool', 'gz', tag + '.jsonl'],
           py(ST + '/envrun.py', 'STACK_GROWTH_D=%d' % D, ST + '/points.py', 'compact', '%s/points_%s_s%d.json' % (W, base, seed), tag)]
    return '%s_g%d_s%d' % (base, D, seed), st
