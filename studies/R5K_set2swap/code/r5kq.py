"""R5K: move the set-2 campaign jobs to R5H's adopted hand-off and queue the hand-off re-runs (laptop sandbox).

    python3 r5kq.py plan                    write plan_r5k.json (rewrites, new re-run jobs, windows, seeds, N) and print it
    python3 r5kq.py tests [--dry]           queue the test jobs (research names, they run first)
    python3 r5kq.py rewrite [--dry] [--only <substr>]   rewritten held jobs: old_jobs/<name> -> new_jobs/<name> -> jobs/queue
    python3 r5kq.py new [--dry] [--only <substr>]       queue the new <1800000000+N>_CMP_h5_*.json re-run jobs

Adopted hand-off (R5H, round 5), r5hstub.py with code3:
  s2k SI1000   p >= 1e-3: U5 (UC cat readout, r = 5, rule K0)    p <= 5e-4: UC, r = 6, rule K1
  s2qj SI1000  UC, r = 6, K1          s2qj SD6  direct readout, r = 6, K1 (same circuit and RNG path as Z2G r = 6)
  s2k SD6      Z2G unchanged (jobs not touched)
Every rewritten job keeps its name, its pass steps and its hand-off seed.  Hand-off outputs go to
{DATA}/R5K_set2swap/ho/<design>_<noise>_<p>/<stem>[.w<a0>_<a1>].r<r>[uc].h<seed>.npz.  R4S pass chunks are read from
md5-checked copies in {DATA}/R5K_set2swap/src (bb6 renamed .jsonl.bb6.npz), R2K and B chunks from their own folders."""
import glob, json, math, os, re, sys, time
HOME = os.path.expanduser('~/mnt/qcat')
J = HOME + '/jobs'
K = HOME + '/studies/R5K_set2swap'
DK = '{DATA}/R5K_set2swap'
STUB = '{DATA}/R5H_handoff2/code3/r5hstub.py'
Q_OF_P = {'0.0001': '2.5e-07', '0.0003': '7.5e-07', '0.0005': '1.25e-06', '0.001': '5e-06'}   # R2K krun.py Q_OF_P
R5HT = '{DATA}/R5H_handoff2/tables'
R5KT = DK + '/tables'
ADOPT = {   # (design, noise, p): (r, UC readout, joint tables dir, rule)
    ('s2k', 'SI1000', '0.001'): (5, True, R5HT + '/SI1000_0.001_r5uc5', 'K0'),
    ('s2k', 'SI1000', '0.0005'): (6, True, R5HT + '/SI1000_0.0005_r6uc5', 'K1'),
    ('s2k', 'SI1000', '0.0003'): (6, True, R5KT + '/SI1000_0.0003_r6uc5', 'K1'),
    ('s2k', 'SI1000', '0.0001'): (6, True, R5KT + '/SI1000_0.0001_r6uc5', 'K1'),
    ('s2qj', 'SI1000', '0.001'): (6, True, R5HT + '/qj_SI1000_0.001_r6uc5', 'K1'),
    ('s2qj', 'SI1000', '0.0005'): (6, True, R5KT + '/qj_SI1000_0.0005_r6uc5', 'K1'),
    ('s2qj', 'SI1000', '0.0003'): (6, True, R5KT + '/qj_SI1000_0.0003_r6uc5', 'K1'),
    ('s2qj', 'SI1000', '0.0001'): (6, True, R5KT + '/qj_SI1000_0.0001_r6uc5', 'K1'),
    ('s2qj', 'SD6', '0.001'): (6, False, R5HT + '/qj_SD6_0.001_r6', 'K1'),
    ('s2qj', 'SD6', '0.0005'): (6, False, R5HT + '/qj_SD6_0.0005_r6', 'K1'),
    ('s2qj', 'SD6', '0.0003'): (6, False, R5KT + '/qj_SD6_0.0003_r6', 'K1'),
    ('s2qj', 'SD6', '0.0001'): (6, False, R5KT + '/qj_SD6_0.0001_r6', 'K1'),
}
BLOCK = {'0.001': (100, 2890), '0.0005': (10000, 11200), '0.0003': (30000, 30460), '0.0001': (40000, 40460)}
# attempts per hand-off window of a reused chunk (about 1 h of a loaded thread, from R5H's laptop logs)
WS = {('s2k', 'SI1000', '0.001'): 12500, ('s2k', 'SI1000', '0.0005'): 12500, ('s2k', 'SI1000', '0.0003'): 20000,
      ('s2k', 'SI1000', '0.0001'): 25000, ('s2qj', 'SI1000', '0.001'): 50000, ('s2qj', 'SI1000', '0.0005'): 30000,
      ('s2qj', 'SD6', '0.001'): 20000, ('s2qj', 'SD6', '0.0005'): 15000}
SEED0 = 76001          # hand-off seeds of new windows and re-runs (R5K range 76001-76899, tests 76901-76999)


def outdir(d, nz, p):
    return '%s/ho/%s_%s_%s' % (DK, d, nz, p)


def r5h_step(d, nz, p, specs, out=None):
    r, uc, td, _ = ADOPT[(d, nz, p)]
    return ['python', STUB, '{PROTOSIM}/runs/pir/%s_%s_%s.pir' % (d, nz, p), Q_OF_P[p], td, out or outdir(d, nz, p),
            str(r)] + list(specs) + (['--uc'] if uc else [])


def spec(stem, seed, w=None):
    return '%s:%d' % (stem, seed) + ('' if w is None else ':%d:%d' % tuple(w))


def parse(name):
    """kind, design, noise, p of a campaign job name"""
    s = name.split('_CMP_', 1)[1]
    if s.endswith('.json'):
        s = s[:-5]
    m = re.match(r'(s2k|s2qj)_(SI1000|SD6)_([0-9.]+)_s(\d+)$', s)
    if m:
        return dict(kind=m.group(1), design=m.group(1), noise=m.group(2), p=m.group(3), seed=int(m.group(4)))
    m = re.match(r'z2g_(s2k|s2qj)_(SI1000|SD6)_([0-9.]+)_(s\d+)_h(\d+)$', s)
    if m:
        return dict(kind='z2g', design=m.group(1), noise=m.group(2), p=m.group(3), src=m.group(4), hseed=int(m.group(5)))
    return None


def windows(n, ws):
    nw = max(1, int(round(n / float(ws))))
    b = [int(round(i * n / nw)) for i in range(nw + 1)]
    return [(b[i], b[i + 1]) for i in range(nw)]


def src_stem(d, nz, p, s):
    if d == 's2qj':
        return '%s/src/s2qj.%s.%s.%s' % (DK, nz, p, s)
    if s.startswith('s54'):
        return '{DATA}/R2K_set2b/ch/s2k.%s.%s.%s' % (nz, p, s)
    return '{DATA}/B_handoff2/heldout/s2k.%s.%s.%s' % (nz, p, s)


def n_total_of(stem):
    loc = stem.replace('{DATA}', HOME + '/studies')
    return int(json.load(open(loc + '.engine.json'))['agg']['shots'])


# reused pass chunks of the campaign (CAMPAIGN.md) whose adopted hand-off is missing; chunks with an R5H output of
# the adopted variant are listed in R5H_DONE (harvested from R5H_handoff2/out)
REUSE = [('s2k', 'SI1000', '0.001', ['s54203', 's54204', 's42002']),
         ('s2k', 'SI1000', '0.0005', ['s54222', 's42021', 's42022']),
         ('s2k', 'SI1000', '0.0003', ['s54121', 's54122']),
         ('s2k', 'SI1000', '0.0001', ['s54101', 's54102', 's54103', 's54104']),
         ('s2qj', 'SI1000', '0.001', ['s7200%d' % i for i in range(1, 8)]),
         ('s2qj', 'SI1000', '0.0005', ['s7220%d' % i for i in range(1, 5)]),
         ('s2qj', 'SD6', '0.001', ['s7210%d' % i for i in range(1, 6)]),
         ('s2qj', 'SD6', '0.0005', ['s7230%d' % i for i in range(1, 5)])]
R5H_DONE = {('s2k', 'SI1000', '0.001'): ['s54201.r5uc.h74171', 's54202.r5uc.h74172', 's42001.r5uc.h74173'],
            ('s2k', 'SI1000', '0.0005'): ['s54221.r6uc.h74301']}
# campaign chunks whose job ran (or runs) the old Z2G hand-off: (design, noise, p, seed, hand-off seed or None = new,
# at_end = the pass job may still be running, so the re-run goes to the end of the block)
CAMP = [('s2k', 'SI1000', '0.001', 86001, None, True), ('s2k', 'SI1000', '0.001', 86002, None, True),
        ('s2k', 'SI1000', '0.001', 86150, None, False), ('s2qj', 'SI1000', '0.001', 87150, None, False),
        ('s2qj', 'SD6', '0.0003', 87900, 87900, False)]
# s2qj SD6 1e-3 s87501 (CMP 160, Z2G r = 6 done) is re-run by the test job test_h5_s2qj_SD6_0.001_s87501_h87501 with
# its own hand-off seed 87501, so K0 must reproduce the Z2G decisions shot for shot


def camp_stem(d, nz, p, S):
    return '{DATA}/R5C_campaign/%s_%s_%s/ch/%s.%s.%s.s%d' % (d, nz, p, d, nz, p, S)


def used_N():
    out = set()
    for d in ('queue', 'running', 'done', 'failed'):
        for f in glob.glob('%s/%s/*.json' % (J, d)):
            m = re.search(r'(18\d{8})_CMP_', os.path.basename(f))
            if m:
                out.add(int(m.group(1)) - 1800000000)
    for f in glob.glob(K + '/old_jobs/*.json') + glob.glob(K + '/new_jobs/*.json'):
        m = re.search(r'(18\d{8})_CMP_', os.path.basename(f))
        if m:
            out.add(int(m.group(1)) - 1800000000)
    return out


def held_jobs():
    return sorted(os.path.basename(f) for f in glob.glob(K + '/old_jobs/*_CMP_*.json'))


def make_plan():
    """rewrites of the held jobs and the new re-run jobs, with windows, seeds and N"""
    held = held_jobs()
    orig_z2g = {}
    for n in held:
        a = parse(n)
        if a and a['kind'] == 'z2g':
            orig_z2g[(a['design'], a['noise'], a['p'], a['src'])] = (n, a['hseed'])
    seed = SEED0
    rew, new = [], []
    for n in held:
        a = parse(n)
        if a is None:
            raise SystemExit('cannot parse ' + n)
        if a['kind'] in ('s2k', 's2qj'):
            rew.append(dict(name=n, kind='fresh', design=a['design'], noise=a['noise'], p=a['p'], seed=a['seed'],
                            stem=camp_stem(a['design'], a['noise'], a['p'], a['seed']), hseed=a['seed'], window=None))
    for d, nz, p, srcs in REUSE:
        for s in srcs:
            st = src_stem(d, nz, p, s)
            nt = n_total_of(st)
            ws = windows(nt, WS[(d, nz, p)])
            o = orig_z2g.get((d, nz, p, s))
            for i, w in enumerate(ws):
                win = None if len(ws) == 1 else list(w)
                if i == 0 and o:
                    rew.append(dict(name=o[0], kind='z2g', design=d, noise=nz, p=p, src=s, stem=st, hseed=o[1], window=win,
                                    n_total=nt))
                else:
                    new.append(dict(kind='reuse', design=d, noise=nz, p=p, src=s, stem=st, hseed=seed, window=win,
                                    n_total=nt, at_end=False))
                    seed += 1
    for d, nz, p, S, hs, at_end in CAMP:
        if hs is None:
            hs = seed; seed += 1
        new.append(dict(kind='camp', design=d, noise=nz, p=p, src='s%d' % S, stem=camp_stem(d, nz, p, S), hseed=hs,
                        window=None, at_end=at_end))
    # N inside the block of the point: spread evenly, re-runs of running chunks at the end of the block
    used = used_N()
    for p, (lo, hi) in BLOCK.items():
        js = [j for j in new if j['p'] == p]
        early = [j for j in js if not j['at_end']]
        late = [j for j in js if j['at_end']]
        for i, j in enumerate(early):
            t = int(lo + (i + 0.5) / len(early) * (hi - 40 - lo))
            k = 0
            while True:
                for c in (t + k, t - k):
                    if lo < c < hi - 30 and c not in used:
                        break
                else:
                    k += 1
                    continue
                break
            j['N'] = c; used.add(c)
        c = hi - 10
        for j in late:
            while c in used:
                c -= 1
            j['N'] = c; used.add(c)
    for j in new:
        w = '' if j['window'] is None else '_w%d' % j['window'][0]
        j['name'] = '%d_CMP_h5_%s_%s_%s_%s%s_h%d.json' % (1800000000 + j['N'], j['design'], j['noise'], j['p'], j['src'], w,
                                                          j['hseed'])
    return dict(time=time.strftime('%Y-%m-%d %H:%M:%S UTC', time.gmtime()), rewrites=rew, new=new, r5h_done={'%s.%s.%s' % k: v for k, v in R5H_DONE.items()},
                adopt={'%s.%s.%s' % k: dict(r=v[0], uc=v[1], tables=v[2], rule=v[3]) for k, v in ADOPT.items()})


def new_steps(j):
    d, nz, p = j['design'], j['noise'], j['p']
    if j['kind'] == 'fresh':
        old = json.load(open(K + '/old_jobs/' + j['name']))
        st = []
        for s in old['steps']:
            if s[0] == 'tool' and s[1] == 'mkdir' and s[2].endswith('/z2g'):
                st.append(['tool', 'mkdir', outdir(d, nz, p)])
            elif s[0] == 'python' and s[1].endswith('/run_r4h.py'):
                assert s[3] == j['stem'] and int(s[5]) == j['hseed'], (s, j)
                st.append(r5h_step(d, nz, p, [spec(j['stem'], j['hseed'])]))
            else:
                st.append(s)
        assert sum(1 for s in st if s[1] == STUB) == 1 and not any('run_r4h' in x for s in st for x in s), st
        return st
    return [['tool', 'mkdir', outdir(d, nz, p)], r5h_step(d, nz, p, [spec(j['stem'], j['hseed'], j['window'])])]


def put(name, steps, dry, where='queue'):
    jid = name[:-5]
    j = {'id': jid, 'cwd': '{PROTOSIM}', 'steps': steps}
    if dry:
        print(json.dumps(j)); return
    tmp = K + '/new_jobs/.%s.tmp' % jid
    json.dump(j, open(tmp, 'w'))
    os.replace(tmp, K + '/new_jobs/' + name)         # keep the new version in new_jobs
    if where == 'queue':
        dst = J + '/queue/' + name
        for d in ('queue', 'running', 'done', 'failed'):
            if glob.glob('%s/%s/*%s' % (J, d, name)):
                raise SystemExit('exists in %s: %s' % (d, name))
        tmp2 = J + '/queue/.%s.tmp' % jid
        json.dump(j, open(tmp2, 'w'))
        os.replace(tmp2, dst)
        print('queued', name)


TESTS = [  # (old job of the kind, test engine seed, attempts) for the fresh chains
    ('1800000380_CMP_s2k_SI1000_0.001_s86003.json', 76901, 2000),
    ('s2k_SI1000_0.0001_s86401', 76902, 2000),
    ('s2qj_SI1000_0.0005_s87151', 76903, 2000),
    ('s2qj_SD6_0.0003_s87801', 76904, 2000)]


def tests(dry):
    """small end-to-end runs of each rewritten kind (test folder), a window of a reused R4S chunk (src copy) and the
    real re-run of s87501 (K0 must equal the campaign's Z2G r = 6 decisions)"""
    t0 = int(time.time())
    k = 0
    for oldname, T, nT in TESTS:
        f = [x for x in glob.glob(K + '/old_jobs/*_CMP_*.json') if os.path.basename(x).endswith(oldname if oldname.endswith('.json') else oldname + '.json')]
        assert len(f) == 1, (oldname, f)
        old = json.load(open(f[0]))
        a = parse(os.path.basename(f[0]))
        d, nz, p, S = a['design'], a['noise'], a['p'], a['seed']
        n = None
        for s in old['steps']:
            for x in s:
                if x.startswith('shots='):
                    n = int(x[6:])
        if n is None:                         # s2qj: r4run.py <noise> <p> <seed> <shots> ...
            s = [s for s in old['steps'] if s[1].endswith('/r4run.py')][0]
            n = int(s[5])
        pre_o = '{DATA}/R5C_campaign/%s_%s_%s' % (d, nz, p); pre_n = DK + '/test/%s_%s_%s' % (d, nz, p)
        steps = []
        for s in old['steps']:
            if s[0] == 'python' and s[1].endswith('/run_r4h.py'):
                continue
            t = []
            for x in s:
                x = x.replace(pre_o, pre_n).replace('s%d' % S, 's%d' % T).replace('seed=%d' % S, 'seed=%d' % T)
                x = x.replace('shots=%d' % n, 'shots=%d' % nT)
                if x == str(S):
                    x = str(T)
                elif x == str(n):
                    x = str(nT)
                t.append(x)
            if t[0] == 'tool' and t[1] == 'mkdir' and t[2].endswith('/z2g'):
                t = ['tool', 'mkdir', DK + '/test/ho/%s_%s_%s' % (d, nz, p)]
            steps.append(t)
        stem = pre_n + '/ch/%s.%s.%s.s%d' % (d, nz, p, T)
        steps.append(r5h_step(d, nz, p, [spec(stem, T)], out=DK + '/test/ho/%s_%s_%s' % (d, nz, p)))
        put('%d_R5K_test_%s_%s_%s_s%d.json' % (t0 + k, d, nz, p, T), steps, dry); k += 1
    st = src_stem('s2qj', 'SD6', '0.001', 's72101')
    put('%d_R5K_test_h5_s2qj_SD6_0.001_s72101_w0.json' % (t0 + k),
        [['tool', 'mkdir', DK + '/test/ho/s2qj_SD6_0.001'],
         r5h_step('s2qj', 'SD6', '0.001', [spec(st, 76905, (0, 2000))], out=DK + '/test/ho/s2qj_SD6_0.001')], dry); k += 1
    st = camp_stem('s2qj', 'SD6', '0.001', 87501)
    put('%d_R5K_test_h5_s2qj_SD6_0.001_s87501_h87501.json' % (t0 + k),
        [['tool', 'mkdir', outdir('s2qj', 'SD6', '0.001')], r5h_step('s2qj', 'SD6', '0.001', [spec(st, 87501)])], dry)


def main():
    a = sys.argv[1:]
    dry = '--dry' in a
    only = a[a.index('--only') + 1] if '--only' in a else None
    if a[0] == 'plan':
        P = make_plan()
        json.dump(P, open(K + '/plan_r5k.json', 'w'), indent=0)
        from collections import Counter
        print('rewrites', len(P['rewrites']), Counter('%s %s %s %s' % (j['kind'], j['design'], j['noise'], j['p']) for j in P['rewrites']))
        print('new', len(P['new']), Counter('%s %s %s %s' % (j['kind'], j['design'], j['noise'], j['p']) for j in P['new']))
        for j in P['new']:
            print('  ', j['name'], j['window'], j.get('n_total'))
        return
    if a[0] == 'tests':
        tests(dry)
        return
    P = json.load(open(K + '/plan_r5k.json'))
    if a[0] == 'rewrite':
        for j in P['rewrites']:
            if only and only not in j['name']:
                continue
            if not os.path.exists(K + '/old_jobs/' + j['name']):
                print('missing original', j['name']); continue
            put(j['name'], new_steps(j), dry)
    elif a[0] == 'new':
        for j in P['new']:
            if only and only not in j['name']:
                continue
            put(j['name'], new_steps(j), dry)


if __name__ == '__main__':
    main()
