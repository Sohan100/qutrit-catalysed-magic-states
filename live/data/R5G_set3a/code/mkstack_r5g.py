"""R5G copy of R4V's mkstack.py (set-3a growth G, off2d placement for set 3a, D on the set-3a pass).
R4V FINAL_STACK job template: writes one laptop worker job that runs the adopted stack of a design from the engine
to P(Y) points, at any physical error rate p.
    python mkstack.py <design> <p> <seed> <shots> <out dir> [--noise N] [--opt D] [--opt P4m] [--opt P5X]
                      [--opt noho] [--queue <jobs/queue dir>] [--name <job name>]
design: dev17l dev22q (set 3b compact), dev18j dev22j (set 3b deep), s3a s3as (set 3a), s2k (set 2b).
p: the string of the PIR file name (0.001, 0.0005, 0.0003, 1e-05, ...).  out dir: a laptop path, '{DATA}/...' allowed.
The adopted options of each design (ADOPTED) are added unless --bare is given.
Options: D = XZ_hyb stage on the pass (set 3b), P4m = R3P's catalyst posterior v4 on the deep pass (adds pass:P4m),
P5X = R3P's Steane posterior v5 with XW (set 3a), rx = set-3a rx circuit, off2d = R2L's growth placement
(set 3b compact, and for set 3a together with G), noho = s2k pass only (no hand-off).
R5G (set 3a): G = growth into the 15x15 code with R5G's g3a.py (production shots and CAND-recovered shots, X split XSW,
Z = A's ZM, XW gap for the P5X arm) and the growth points file gpoints_<design>_<noise>_<p>_s<seed>.json (g3a_points.py),
D = XZ_hyb on the production shots with est >= 1e-5 (r5g_d.py) and its paired points file dpoints_*.json.
The job prints nothing useful itself: the points land in <out dir>/points_<design>_<noise>_<p>_s<seed>.json.
Several chunks of one point are merged by running points.py once over all their stems (see FINAL_STACK.md).
"""
import argparse, json, os, time

STACK = '{DATA}/R4V_verify/stack'
R5G = '{DATA}/R5G_set3a/code'
NOISE = {'dev17l': 'SI1000', 'dev22q': 'SD6', 'dev18j': 'SI1000', 'dev22j': 'SD6', 's3a': 'SI1000', 's3as': 'SD6', 's2k': 'SI1000'}
FAM = {'dev17l': 'compact', 'dev22q': 'compact', 'dev18j': 'deep', 'dev22j': 'deep', 's3a': 's3a', 's3as': 's3a', 's2k': 's2k'}
# production lam_soft q of t60t / t60b per design and p (c17, c23, c25 production queues); other p: linear in p from 1e-3
QTAB = {
    'dev17l.SI1000': {'1e-05': 1.4e-7, '3e-05': 4.2e-7, '0.0001': 1.4e-6, '0.0003': 4.2e-6, '0.0005': 7e-6, '0.001': 1.4e-5,
                      '0.002': 9e-5, '0.003': 1.35e-4, '0.005': 2.25e-4, '0.01': 4.5e-4},
    'dev22q.SD6': {'1e-05': 9e-7, '3e-05': 2.7e-6, '0.0001': 9e-6, '0.0003': 2.7e-5, '0.0005': 2.1e-5, '0.001': 9e-5,
                   '0.002': 1.8e-4, '0.003': 2.7e-4, '0.005': 4.5e-4},
    'dev18j.SI1000': {'1e-05': 6.5e-8, '3e-05': 1.95e-7, '0.0001': 6.5e-7, '0.0003': 1.95e-6, '0.0005': 3.3e-6, '0.001': 6.5e-6,
                      '0.002': 4.2e-5, '0.003': 6.3e-5, '0.005': 1.05e-4},
    'dev22j.SD6': {'1e-05': 3e-7, '3e-05': 9e-7, '0.0001': 3e-6, '0.0003': 9e-6, '0.0005': 8e-6, '0.001': 3e-5, '0.002': 6e-5,
                   '0.003': 9e-5},
    's3a.SI1000': {'1e-05': 6.6e-8, '3e-05': 1.98e-7, '0.0001': 6.6e-7, '0.0003': 1.98e-6, '0.0005': 3.3e-6, '0.001': 6.5e-6,
                   '0.002': 1.3e-5, '0.003': 1.95e-5},
    's3as.SD6': {'1e-05': 1.6e-7, '3e-05': 4.8e-7, '0.0001': 1.6e-6, '0.0003': 4.8e-6, '0.0005': 8e-6, '0.001': 3e-5, '0.002': 6e-5,
                 '0.003': 9e-5},
}
DTHR = {'dev17l': '1e-5', 'dev22q': '1e-4'}        # R2I's D-stage threshold on the production est
# options of the adopted stack (VERIFIED.md round 4, Decisions), applied unless --bare
ADOPTED = {'dev17l': ['off2d'], 'dev22q': ['D', 'off2d'], 'dev18j': ['P4m'], 'dev22j': ['P4m', 'D'], 's3a': ['P5X', 'rx', 'G'],
           's3as': ['rx', 'G'], 's2k': []}      # R5G round 5: s3a rx circuit, set-3a growth G


def qof(design, noise, p):
    t = QTAB.get('%s.%s' % (design, noise), {})
    if p in t:
        return '%g' % t[p]
    return '%g' % (t['0.001'] * float(p) / 1e-3)


def py(*a):
    return ['python'] + list(a)


def job(a):
    d, p, S, n, W = a.design, a.p, int(a.seed), int(a.shots), a.out.rstrip('/')
    N = a.noise or NOISE[d]
    fam = FAM[d]
    opts = set(a.opt or []) | (set() if a.bare else set(ADOPTED[d]))
    steps = [['tool', 'mkdir', W]]
    pts = '%s/points_%s_%s_%s_s%d.json' % (W, d, N, p, S)
    if fam in ('compact', 'deep'):
        q = qof(d, N, p)
        prod = '{PROTOSIM}/runs/pir/%s_%s_%s' % (d, N, p)
        pd = '%s/pir_s%d' % (W, S)                       # per-job copy of the rx PIR (no race between jobs)
        dx = d + 'rx'
        pir = '%s/%s_%s_%s.pir' % (pd, dx, N, p)
        tag = '%s/%s.%s.%s.s%d' % (W, dx, N, p, S)
        steps += [['tool', 'mkdir', pd],
                  py('{DATA}/R2I_compact/code/rt_outer.py', prod, pir[:-4]),
                  ['protosim', pir, 'direct', 'shots=%d' % n, 'seed=%d' % S, 'abort=1', 'out=' + tag + '.jsonl', '>', tag + '.engine.json'],
                  py('{SCRATCH}/t60t.py', pir, tag + '.jsonl', str(n), 'layers', q, 'q' + q, '>', tag + '.t60t.log'),
                  py(STACK + '/stage.py', 'pass', tag, pir, q, dx, N)]
        if fam == 'compact':
            if 'off2d' in opts:      # R2L's off2d growth placement (STACK_GROWTH env read by stage_impl)
                steps.append(py(STACK + '/envrun.py', 'STACK_GROWTH=off2d', STACK + '/stage.py', 'growth', tag, pir, q, dx, N, 'p=' + p))
            else:
                steps.append(py(STACK + '/stage.py', 'growth', tag, pir, q, dx, N, 'p=' + p))
            if 'D' in opts:
                steps.append(py('{DATA}/R4V_verify/code/wrap.py', tag + '.d.log', '{DATA}/R4V_verify/code/r2i_d.py', tag, pir, q, DTHR[d]))
        else:
            steps += [['tool', 'cp', tag + '.r2iC.npz', tag + '.cand.npz'],
                      py(STACK + '/envrun.py', 'R2M_PIRDIR=' + pd, '{DATA}/R2M_deep/code/A/g3m.py', dx, N, p, '--tags', tag, '--out', W,
                         '--work', W + '/gwork', '--cand', '>', tag + '.g3m.log')]
            if 'P4m' in opts:
                steps.append(py('{DATA}/R4V_verify/code/wrap.py', tag + '.p5.log', '{DATA}/R4V_verify/p4code/catcand5.py', pir,
                                tag + '.jsonl', str(n), q, tag + '.p5.npz', '2e-2', '1e-2'))
            if 'D' in opts:
                steps.append(py('{DATA}/R4V_verify/code/wrap.py', tag + '.dport.log', '{DATA}/R2M_deep/code/D/dport.py', pir,
                                tag + '.jsonl', str(n), q, '%s.jsonl.q%s.npz' % (tag, q), tag + '.dport.npz', '1e-5'))
        steps += [['tool', 'gz', tag + '.jsonl'], py(STACK + '/points.py', fam, pts, tag)]
    elif fam == 's3a':
        q = qof(d, N, p)
        pir = '{PROTOSIM}/runs/pir/%s_%s_%s.pir' % (d, N, p)
        tag = '%s/%s.%s.%s.s%d' % (W, d, N, p, S)
        if 'rx' in opts:                                  # rx circuit (real-time correction of single-gate flips)
            pd = '%s/pir_s%d' % (W, S)
            pir = '%s/%srx_%s_%s.pir' % (pd, d, N, p)
            tag = '%s/%srx.%s.%s.s%d' % (W, d, N, p, S)
            steps += [['tool', 'mkdir', pd], py('{DATA}/R2I_compact/code/rt_outer.py', '{PROTOSIM}/runs/pir/%s_%s_%s' % (d, N, p), pir[:-4])]
        steps += [['protosim', pir, 'direct', 'shots=%d' % n, 'seed=%d' % S, 'abort=1', 'out=' + tag + '.jsonl', '>', tag + '.engine.json'],
                  py('{SCRATCH}/t60b.py', pir, tag + '.jsonl', str(n), 'layers', q, 'q' + q, '>', tag + '.t60b.log'),
                  ['tool', 'gz', tag + '.jsonl'],
                  py('{DATA}/R2J_steane/code/cand3.py', pir, tag + '.jsonl.gz', str(n), q, tag + '.cand.npz', '>', tag + '.cand.log')]
        if 'P5X' in opts:
            steps += [py('{DATA}/R4V_verify/code/wrap.py', tag + '.rs5.log', STACK + '/rescore5.py', pir, tag + '.jsonl.gz', tag + '.cand.npz', tag + '.rs5.npz', '1e-4'),
                      py('{DATA}/R4V_verify/code/wrap.py', tag + '.xw.log', STACK + '/xre2.py', pir, tag + '.jsonl.gz', tag + '.cand.npz', tag + '.xw.npz', q)]
        steps.append(py(STACK + '/points.py', 's3a', pts, tag))
        if 'D' in opts:      # R5G: D (XZ_hyb) on the production shots with est >= 1e-5, paired points file
            steps += [py(R5G + '/r5g_d.py', tag, pir, q, '1e-5', '>', tag + '.d.log'),
                      py(R5G + '/d_points.py', '%s/dpoints_%s_%s_%s_s%d.json' % (W, d, N, p, S), tag, '--ddir', W)]
        if 'G' in opts or 'Gf' in opts:   # R5G: growth into the 15x15 code with ZM, CAND and P5X shots entering growth
            place = ['--place', 'off2d'] if 'off2d' in opts else []
            sfx = '_off2d' if 'off2d' in opts else ''
            filt = ['--rec-min-db', '40'] if 'Gf' in opts else []    # Gf: grow recovered shots with pass-side key >= 40 dB only
            for only in ('prod', 'rec'):
                f = '%s.g3a%s_%s.npz' % (tag, sfx, only[0])
                steps.append(py(R5G + '/g3a.py', 'chunk', tag, pir, q, N, '--p', p, '--only', only, *place,
                                *(filt if only == 'rec' else []), '--out', f, '--work', W + '/gwork', '>', f[:-4] + '.log'))
            steps.append(py(R5G + '/g3a_points.py', '%s/gpoints_%s_%s_%s_s%d%s.json' % (W, d, N, p, S, sfx), tag, '--grow', W,
                            '--pir', pir, '--suffix', sfx, *filt))
    else:   # s2k
        pir = '{PROTOSIM}/runs/pir/s2k_%s_%s.pir' % (N, p)
        tag = '%s/ch/s2k.%s.%s.s%d' % (W, N, p, S)
        steps += [['tool', 'mkdir', W + '/ch'],
                  ['protosim', pir, 'direct', 'shots=%d' % n, 'seed=%d' % S, 'abort=1', 'out=' + tag + '.jsonl', '>', tag + '.engine.json'],
                  py('{DATA}/R2K_set2b/code/krun.py', 'chunk', pir, tag, str(n), p, 'pass' if 'noho' in opts else 'ho', str(S), '>', tag + '.krun.log'),
                  py(STACK + '/points.py', 's2k', pts, tag)]
    return steps


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('design'); ap.add_argument('p'); ap.add_argument('seed'); ap.add_argument('shots'); ap.add_argument('out')
    ap.add_argument('--noise'); ap.add_argument('--opt', action='append'); ap.add_argument('--queue'); ap.add_argument('--name')
    ap.add_argument('--bare', action='store_true', help='do not add the adopted options of the design')
    a = ap.parse_args()
    name = a.name or '%d_stack_%s_%s_s%s' % (time.time(), a.design, a.p.replace('.', '_'), a.seed)
    j = {'id': name, 'cwd': '{PROTOSIM}', 'steps': job(a)}
    if a.queue:
        json.dump(j, open(os.path.join(a.queue, name + '.json'), 'w'))
        print('queued', name)
    else:
        print(json.dumps(j, indent=1))


if __name__ == '__main__':
    main()
