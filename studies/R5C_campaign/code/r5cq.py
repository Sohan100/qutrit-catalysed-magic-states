"""R5C campaign queue writer (run in the laptop sandbox).
  python3 r5cq.py s3   <N> <design> <p> <seed> <shots> <out dir> [<name>]   set 3 via R4V's mkstack.job (adopted options)
  python3 r5cq.py s2k  <N> <noise> <p> <seed> <attempts> [<name>]           engine, krun pass (catE, W30), points, Z2G
  python3 r5cq.py s2qj <N> <noise> <p> <seed> <attempts> [<name>]           r4run (PROD_W30_A3 arms), s_pool, Z2G (r = 6)
  python3 r5cq.py z2g  <N> <design> <noise> <p> <hseed> <src stem> [<name>] Z2G on an existing pass chunk (copies it)
  python3 r5cq.py val  <N> <design> <noise> <p> [<name>]                    zslice_gauge, full_safe, full_safe_pairs
Job files: jobs/queue/<1800000000+N>_CMP_<name>.json, never overwritten (queue, running, done, failed are checked).
Outputs: {DATA}/R5C_campaign/<design>_<noise>_<p>/ (ch: pass chunks, z2g: hand-off npz), tables in
{DATA}/R5C_campaign/tables/<design>_<noise>_<p> (Z2G joint tables) and tables/r4s (s2qj pass tables)."""
import argparse, glob, json, os, sys
HOME = os.path.expanduser('~/mnt/qcat')
sys.path.insert(0, HOME + '/studies/R4V_verify/stack')
import mkstack
Q = HOME + '/jobs'
D = '{DATA}/R5C_campaign'
Z2G = D + '/code/z2g'
STACK = '{DATA}/R4V_verify/stack'
Q_OF_P = {'1e-05': 2.5e-8, '3e-05': 7.5e-8, '0.0001': 2.5e-7, '0.0003': 7.5e-7, '0.0005': 1.25e-6, '0.001': 5e-6,
          '0.002': 2e-5}           # R2K krun.py and R4S r4run.py (production lam_q of the set-2 pass decode)


def exists(name):
    return any(glob.glob('%s/%s/*%s.json' % (Q, d, name)) for d in ('queue', 'running', 'done', 'failed'))


def write(N, name, steps, dry=False):
    suffix = name
    name = '%d_CMP_%s' % (1800000000 + int(N), name)
    if exists('_CMP_' + suffix):
        print('skip (exists)', name); return False
    j = {'id': name, 'cwd': '{PROTOSIM}', 'steps': steps}
    if dry:
        print(json.dumps(j, indent=0)); return True
    tmp = '%s/queue/.%s.tmp' % (Q, name)
    json.dump(j, open(tmp, 'w'))
    os.replace(tmp, '%s/queue/%s.json' % (Q, name))
    print('queued', name)
    return True


def py(*a):
    return ['python'] + list(a)


def z2g_step(design, noise, p, stem, hseed, W, extra=()):
    nm = os.path.basename(stem)
    out = '%s/z2g/%s.h%s.npz' % (W, nm, hseed)
    return py(Z2G + '/hoz/run_r4h.py', '{PROTOSIM}/runs/pir/%s_%s_%s.pir' % (design, noise, p), stem, out, str(hseed),
              repr(Q_OF_P[p]), '%s/tables/%s_%s_%s' % (D, design, noise, p), *extra, '--circ', '%s/z2g/circ_%s' % (W, nm),
              '>', out[:-4] + '.log')


def s2k(a, dry):
    N, noise, p, S, n = a[0], a[1], a[2], int(a[3]), int(a[4])
    W = '%s/s2k_%s_%s' % (D, noise, p)
    pir = '{PROTOSIM}/runs/pir/s2k_%s_%s.pir' % (noise, p)
    st = '%s/ch/s2k.%s.%s.s%d' % (W, noise, p, S)
    steps = [['tool', 'mkdir', W + '/ch'], ['tool', 'mkdir', W + '/z2g'],
             ['protosim', pir, 'direct', 'shots=%d' % n, 'seed=%d' % S, 'abort=1', 'out=' + st + '.jsonl', '>', st + '.engine.json'],
             py('{DATA}/R2K_set2b/code/krun.py', 'chunk', pir, st, str(n), p, 'pass', str(S), '>', st + '.krun.log'),
             ['tool', 'gz', st + '.jsonl'],
             py(STACK + '/points.py', 's2k', '%s/points_s2k_%s_%s_s%d.json' % (W, noise, p, S), st),
             z2g_step('s2k', noise, p, st, S, W)]
    return write(N, a[5] if len(a) > 5 else 's2k_%s_%s_s%d' % (noise, p, S), steps, dry)


def s2qj(a, dry):
    N, noise, p, S, n = a[0], a[1], a[2], int(a[3]), int(a[4])
    W = '%s/s2qj_%s_%s' % (D, noise, p)
    st = '%s/ch/s2qj.%s.%s.s%d' % (W, noise, p, S)
    steps = [['tool', 'mkdir', W + '/ch'], ['tool', 'mkdir', W + '/z2g'],
             py('{DATA}/R4S_set2a/code/r4run.py', noise, p, str(S), str(n), W + '/ch', D + '/tables/r4s', '{CODE}/win/protosim.exe',
                '>', st + '.r4run.log'),
             py('{DATA}/R4S_set2a/code/s_pool.py', st + '.pool', st),
             ['tool', 'cp', st + '.bb6.npz', st + '.jsonl.bb6.npz'],
             z2g_step('s2qj', noise, p, st, S, W, ('--nojx',))]
    return write(N, a[5] if len(a) > 5 else 's2qj_%s_%s_s%d' % (noise, p, S), steps, dry)


def z2g(a, dry):
    """Z2G on an existing pass chunk <src stem> (R2K / R4S folder): copy jsonl.gz, the production pass decode and the
    engine record into <W>/reuse, then run the hand-off there (src bb6 name: .jsonl.bb6.npz or .bb6.npz)"""
    N, design, noise, p, hs, src = a[0], a[1], a[2], a[3], int(a[4]), a[5]
    W = '%s/%s_%s_%s' % (D, design, noise, p)
    nm = os.path.basename(src)
    st = '%s/reuse/%s' % (W, nm)
    loc = src.replace('{DATA}', HOME + '/studies')
    bb = src + ('.jsonl.bb6.npz' if os.path.exists(loc + '.jsonl.bb6.npz') else '.bb6.npz')
    for f in (loc + '.jsonl.gz', loc + '.engine.json', bb.replace('{DATA}', HOME + '/studies')):
        if not os.path.exists(f):
            raise SystemExit('missing ' + f)
    steps = [['tool', 'mkdir', W + '/reuse'], ['tool', 'mkdir', W + '/z2g'],
             ['tool', 'cp', src + '.jsonl.gz', st + '.jsonl.gz'], ['tool', 'cp', src + '.engine.json', st + '.engine.json'],
             ['tool', 'cp', bb, st + '.jsonl.bb6.npz'],
             z2g_step(design, noise, p, st, hs, W, ('--nojx',) if design == 's2qj' else ())]
    return write(N, a[6] if len(a) > 6 else 'z2g_%s_%s_%s_%s_h%d' % (design, noise, p, nm.split('.')[-1], hs), steps, dry)


def val(a, dry):
    N, design, noise, p = a[0], a[1], a[2], a[3]
    W = '%s/val' % D
    pir = '{PROTOSIM}/runs/pir/%s_%s_%s.pir' % (design, noise, p)
    q = repr(Q_OF_P[p]); td = '%s/tables/%s_%s_%s' % (D, design, noise, p); circ = '%s/circ_%s_%s_%s' % (W, design, noise, p)
    tag = '%s/%s_%s_%s' % (W, design, noise, p)
    r = '6' if design == 's2qj' else '5'
    steps = [['tool', 'mkdir', W],
             py(Z2G + '/hoz/zslice_gauge.py', pir, q, td, circ, r, '>', tag + '.zslice_gauge.log'),
             py(Z2G + '/hoz/full_safe.py', pir, q, td, circ, tag + '.full_safe.json', '>', tag + '.full_safe.log'),
             py(Z2G + '/hoz/full_safe_pairs.py', pir, q, td, circ, tag + '.full_safe_pairs.json', Z2G + '/safe_pairs_%s.json' % noise,
                '>', tag + '.full_safe_pairs.log')]
    return write(N, a[4] if len(a) > 4 else 'val_%s_%s_%s' % (design, noise, p), steps, dry)


def s3(a, dry):
    ns = argparse.Namespace(design=a[1], p=a[2], seed=a[3], shots=a[4], out=a[5], noise=None, opt=None, bare=False)
    return write(a[0], a[6] if len(a) > 6 else '%s_%s_s%s' % (a[1], a[2], a[3]), mkstack.job(ns), dry)



QTAB13 = {'dev17l': '1.4e-05', 'dev22q': '9e-05', 'dev18j': '6.5e-06', 'dev22j': '3e-05'}


def rcg(j, dry):
    """reuse a compact rx chunk of R2I (pass stages done): copy its pass files, grow it with off2d (adopted placement)"""
    d, nz, s = j['design'], j['noise'], j['src']
    q = QTAB13[d]
    src = '{DATA}/R2I_compact/rx/%srx.%s.0.001.%s' % (d, nz, s)
    W = '%s/reuse/%s_%s_0.001' % (D, d, nz)
    st = '%s/%srx.%s.0.001.%s' % (W, d, nz, s)
    pir = '{DATA}/R2I_compact/pir/%srx_%s_0.001.pir' % (d, nz)
    steps = [['tool', 'mkdir', W]] + [['tool', 'cp', src + x, st + x] for x in ('.engine.json', '.jsonl.q%s.npz' % q, '.r2iC.npz', '.r2iV.json')]
    if d == 'dev22q':
        steps.append(['tool', 'cp', '{DATA}/R4V_verify/d22/%srx.%s.0.001.%s.r2iD.npz' % (d, nz, s), st + '.r2iD.npz'])
    steps.append(py(STACK + '/envrun.py', 'STACK_GROWTH=off2d', STACK + '/stage.py', 'growth', src + '::' + st, pir, q, d + 'rx', nz, 'p=0.001'))
    return write(j['N'], j['name'], steps, dry)


def rdv(j, dry):
    """reuse R2M's deep rx chunks: copy pass files (t60t, C' = cand, P4m, D, existing g3m), compute the pass volume"""
    d, nz = j['design'], j['noise']
    q = QTAB13[d]
    W = '%s/reuse/%s_%s_0.001' % (D, d, nz)
    pir = '{DATA}/R2M_deep/pir/%srx_%s_0.001.pir' % (d, nz)
    steps = [['tool', 'mkdir', W]]
    for s in j['srcs']:
        nm = '%srx.%s.0.001.%s' % (d, nz, s)
        src, st = '{DATA}/R2M_deep/ho/' + nm, W + '/' + nm
        steps += [['tool', 'cp', src + x, st + x] for x in ('.engine.json', '.jsonl.q%s.npz' % q, '.cand.npz')]
        steps += [['tool', 'cp', src + '.cand.npz', st + '.r2iC.npz'],
                  ['tool', 'cp', '{DATA}/R4V_verify/p4/%s.p5.npz' % nm, st + '.p5.npz']]
        if d == 'dev22j':
            steps.append(['tool', 'cp', '{DATA}/R4V_verify/dd/%s.dport.npz' % nm, st + '.dport.npz'])
        if s in ('s52201', 's52202', 's52301', 's52302'):
            steps.append(['tool', 'cp', '{DATA}/R2M_deep/gho/%s.g3m.npz' % nm, st + '.g3m.npz'])
        steps.append(py(STACK + '/stage.py', 'pass', src + '::' + st, pir, q, d + 'rx', nz))
    return write(j['N'], j['name'], steps, dry)


def rdg(j, dry):
    """reuse R2M's deep rx chunks: growth (g3m, ZM + C') on a chunk that has none yet"""
    d, nz, s = j['design'], j['noise'], j['src']
    W = '%s/reuse/%s_%s_0.001' % (D, d, nz)
    nm = '%srx.%s.0.001.%s' % (d, nz, s)
    steps = [['tool', 'mkdir', W], py(STACK + '/envrun.py', 'R2M_PIRDIR={DATA}/R2M_deep/pir', '{DATA}/R2M_deep/code/A/g3m.py',
                                       d + 'rx', nz, '0.001', '--tags', '{DATA}/R2M_deep/ho/' + nm, '--out', W, '--work', W + '/gwork',
                                       '--cand', '>', W + '/' + nm + '.g3m.log')]
    return write(j['N'], j['name'], steps, dry)


def from_plan(a, dry):
    """queue the plan rows whose stream or kind matches one of the given selectors"""
    rows = json.load(open(a[0]))
    sel = set(a[1:])
    n = 0
    for j in rows:
        if not (j['stream'] in sel or j['kind'] in sel or 'all' in sel):
            continue
        k = j['kind']
        if k == 's3':
            ok = s3([str(j['N']), j['design'], j['p'], str(j['seed']), str(j['shots']), j['out'], j['name']], dry)
        elif k in ('s2k', 's2qj'):
            ok = {'s2k': s2k, 's2qj': s2qj}[k]([str(j['N']), j['noise'], j['p'], str(j['seed']), str(j['shots']), j['name']], dry)
        elif k == 'z2g':
            src = '{DATA}/%s/%s.%s.%s.%s' % (j.get('srcdir', 'R4S_set2a/ho'), j['design'], j['noise'], j['p'], j['src'])
            ok = z2g([str(j['N']), j['design'], j['noise'], j['p'], str(j['hseed']), src, j['name']], dry)
        else:
            ok = {'rcg': rcg, 'rdv': rdv, 'rdg': rdg}[k](j, dry)
        n += bool(ok)
    print('queued', n)


if __name__ == '__main__':
    dry = '--dry' in sys.argv
    args = [x for x in sys.argv[2:] if x != '--dry']
    {'s3': s3, 's2k': s2k, 's2qj': s2qj, 'z2g': z2g, 'val': val, 'plan': from_plan}[sys.argv[1]](args, dry)
