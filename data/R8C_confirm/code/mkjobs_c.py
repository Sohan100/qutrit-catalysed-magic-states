"""R8C job writer (laptop worker jobs), mkjobs8 generalized to any p.  Kinds:
  chunk  <base> <noise> <p> <seed> <shots>   held-out chunk grown into 11x11: rx circuit, engine, t60t, C, growth (off2d,
                                             D = 11), D (SD6), points, hist8 summary.  Outputs out/<base>_<p>_g11/
  census <base> <noise> <p> <rows>           single-fault census of the rx circuit through the stack, out/cen_<base>_<p>/
  cult   <noise> <d1> <p> <seed> [secs]      exact-T cultivation chunk, same command as the campaign CULT jobs, cult/
Writes <outdir>/<epoch>_R8C_<name>.json.   python mkjobs_c.py <outdir> <kind> ... [--t0 epoch]"""
import json, sys, time, os
DATA = '{DATA}'
R = DATA + '/R8C_confirm'
R7 = DATA + '/R7D_design'
ST = R7 + '/code/stack7'
# production lam_soft q of t60t per design family and p (R4V mkstack QTAB: dev22q for SD6, dev17l for SI1000)
Q = {('SD6', '0.0005'): '2.1e-05', ('SD6', '0.001'): '9e-05', ('SD6', '0.002'): '0.00018',
     ('SI1000', '0.0005'): '7e-06', ('SI1000', '0.001'): '1.4e-05', ('SI1000', '0.002'): '9e-05'}


def py(*a):
    return ['python'] + list(a)


def chunk(base, noise, p, seed, shots):
    q = Q[(noise, p)]
    W = '%s/out/%s_%s_g11' % (R, base, p)
    pd = '%s/pir_s%d' % (W, seed)
    pir = '%s/%srx_%s_%s.pir' % (pd, base, noise, p)
    tag = '%s/%srx.%s.%s.s%d' % (W, base, noise, p, seed)
    st = [['tool', 'mkdir', W], ['tool', 'mkdir', pd],
          py(DATA + '/R2I_compact/code/rt_outer.py', '%s/pir/%s_%s_%s' % (R, base, noise, p), pir[:-4]),
          ['protosim', pir, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + tag + '.jsonl', '>', tag + '.engine.json'],
          py('{SCRATCH}/t60t.py', pir, tag + '.jsonl', str(shots), 'layers', q, 'q' + q, '>', tag + '.t60t.log'),
          py(ST + '/stage.py', 'pass', tag, pir, q, base + 'rx', noise),
          py(ST + '/envrun.py', 'STACK_GROWTH=off2d', 'STACK_GROWTH_D=11', ST + '/stage.py', 'growth', tag, pir, q, base + 'rx',
             noise, 'p=' + p)]
    if noise == 'SD6':
        st.append(py(DATA + '/R4V_verify/code/wrap.py', tag + '.d.log', DATA + '/R4V_verify/code/r2i_d.py', tag, pir, q, '1e-4'))
    st += [['tool', 'gz', tag + '.jsonl'],
           py(ST + '/envrun.py', 'STACK_GROWTH_D=11', ST + '/points.py', 'compact', '%s/points_%s_s%d.json' % (W, base, seed), tag),
           py(DATA + '/R4V_verify/code/wrap.py', tag + '.hist.log', ST + '/envrun.py', 'STACK_GROWTH_D=11', R + '/code/hist8.py',
              '%s/hist_%s_%s_s%d.json' % (W, base, p, seed), tag)]
    return '%s_%s_s%d' % (base, p.replace('0.', 'p'), seed), st


def census(base, noise, p, rows):
    q = Q[(noise, p)]
    W = '%s/out/cen_%s_%s' % (R, base, p)
    pir = '%s/%srx_%s_%s.pir' % (W, base, noise, p)
    tag = '%s/%srx.%s.%s.s0' % (W, base, noise, p)
    st = [['tool', 'mkdir', W],
          py(DATA + '/R2I_compact/code/rt_outer.py', '%s/pir/%s_%s_%s' % (R, base, noise, p), pir[:-4]),
          ['protosim', pir, 'single', 'samples=2', 'dump=1', 'out=' + W + '/raw.jsonl', '>', W + '/single.json'],
          py(R7 + '/code/conv_single.py', W + '/raw.jsonl', tag),
          py('{SCRATCH}/t60t.py', pir, tag + '.jsonl', str(rows), 'layers', q, 'q' + q, '>', tag + '.t60t.log'),
          py(ST + '/stage.py', 'pass', tag, pir, q, base + 'rx', noise),
          py(ST + '/envrun.py', 'STACK_GROWTH=off2d', 'STACK_GROWTH_D=11', 'R2I_ZERO_NOISE=1', 'G3BLOCK=4000', ST + '/stage.py',
             'growth', tag, pir, q, base + 'rx', noise, 'p=' + p)]
    if noise == 'SD6':
        st.append(py(DATA + '/R4V_verify/code/wrap.py', tag + '.d.log', DATA + '/R4V_verify/code/r2i_d.py', tag, pir, q, '1e-4'))
    st += [py(R7 + '/code/census_check.py', tag, noise, '>', W + '/census.json'),
           ['tool', 'gz', tag + '.jsonl'], ['tool', 'gz', W + '/raw.jsonl']]
    return 'cen_%s_%s' % (base, p.replace('0.', 'p')), st


def cult(noise, d1, p, seed, secs=3300):
    out = R + '/cult'
    st = [['tool', 'mkdir', out],
          ['python', DATA + '/R5C_campaign/cult/cult/src/run_cult.py', '--noise', noise, '--d1', str(d1), '--p', p, '--seed', str(seed),
           '--shots', '100000000000', '--max_seconds', str(secs), '--out_dir', out, '>', '%s/%s_d%s_p%s_s%d.log' % (out, noise, d1, p, seed)]]
    return 'cult_%s_d%s_%s_s%d' % (noise, d1, p.replace('0.', 'p'), seed), st, DATA + '/R5C_campaign/cult/cult/src'


if __name__ == '__main__':
    outdir, kind = sys.argv[1], sys.argv[2]
    a = sys.argv[3:]
    t0 = int(time.time())
    if '--t0' in a:
        i = a.index('--t0'); t0 = int(a[i + 1]); a = a[:i] + a[i + 2:]
    cwd = '{PROTOSIM}'
    if kind == 'chunk':
        name, steps = chunk(a[0], a[1], a[2], int(a[3]), int(a[4]))
    elif kind == 'census':
        name, steps = census(a[0], a[1], a[2], int(a[3]))
    else:
        name, steps, cwd = cult(a[0], int(a[1]), a[2], int(a[3]), *(int(x) for x in a[4:5]))
    jid = '%d_R8C_%s' % (t0, name)
    os.makedirs(outdir, exist_ok=True)
    json.dump({'id': jid, 'cwd': cwd, 'steps': steps}, open(os.path.join(outdir, jid + '.json'), 'w'), indent=1)
    print(jid)
