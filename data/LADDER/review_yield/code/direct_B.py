"""Check 1 of the yield review: B from the engine's direct mode at a very low rate.

    python3 direct_B.py <name> <noise> <p> <shots> <seed> [<seed> ...]

Per seed: protosim_r12 <pir> direct shots seed abort=1 out=..., then the production acceptance
(SoftAnalyzer(policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=q, rej_mode='mark').load) on every
non-aborted row, in batches. Per chunk we write <tag>.sum.json (engine counts, kept count, reasons of the rejected
non-aborted rows, kept count among rows with nf = 0) and keep the rows with nf > 0 in <tag>.nf.jsonl.gz.
The raw engine output is removed after it is processed."""
import gzip, json, os, subprocess, sys, time
import numpy as np

BASE = '@QCAT_ROOT@'
P = BASE + '/root/home/claude/work/protosim'
ENG = BASE + '/data/R12R_rtcorr/engine/protosim_r12'
R = BASE + '/data/LADDER/review_yield'
Q0 = {'SD6': 9e-5, 'SI1000': 1.4e-5}
BATCH = 40000
os.chdir(P)
sys.path.insert(0, P)
from post.soft import SoftAnalyzer  # noqa: E402

name, noise, p, shots = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4])
seeds = [int(x) for x in sys.argv[5:]]
pir = '%s/data/LADDER/pir/%s/%s_%s_%s.pir' % (BASE, name, name, noise, p)
q = float('%.3g' % (Q0[noise] * float(p) / 1e-3))
W = R + '/direct'
os.makedirs(W, exist_ok=True)
t0 = time.time()
A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=q, rej_mode='mark')
ps_cols = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
print('analyzer %.0fs, q %g, ndet %d, PS dets %d' % (time.time() - t0, q, A.ndet, ps_cols.sum()), flush=True)

for seed in seeds:
    tag = '%s/%s_%s_%s.s%d' % (W, name, noise, p, seed)
    if os.path.exists(tag + '.sum.json'):
        continue
    out = tag + '.jsonl'
    t1 = time.time()
    r = subprocess.run([ENG, pir, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + out],
                       capture_output=True, text=True, check=True)
    agg = json.loads(r.stdout)
    json.dump(agg, open(tag + '.engine.json', 'w'))
    te = time.time() - t1
    c = dict(rows=0, rows_loaded=0, kept=0, rej_ps_nonaborted=0, rej_pass_rule=0, rej_final_syn=0, rej_lambda=0,
             rows_nf0=0, kept_nf0=0, rows_nfpos=0, kept_nfpos=0, not_loaded=0)
    gz = gzip.open(tag + '.nf.jsonl.gz', 'wt')
    tmp = tag + '.batch.jsonl'

    def flush(lines):
        with open(tmp, 'w') as fh:
            fh.write('\n'.join(lines) + '\n')
        sh = A.load(tmp)
        D = sh['D']
        ok = sh['ok']
        c['rows'] += len(lines)
        c['rows_loaded'] += len(ok)
        c['kept'] += int(ok.sum())
        rows = [json.loads(s) for s in lines]
        keep = [d for d in rows if d.get('st') in ('accepted', 'completed') and 'fin' in d]
        assert len(keep) == len(ok)
        c['not_loaded'] += len(rows) - len(keep)
        nf = np.array([d.get('nf', -1) for d in keep])
        c['rows_nf0'] += int((nf == 0).sum()); c['kept_nf0'] += int(ok[nf == 0].sum())
        c['rows_nfpos'] += int((nf > 0).sum()); c['kept_nfpos'] += int(ok[nf > 0].sum())
        if len(keep):
            ps = D[:, ps_cols].any(axis=1)
            tl = A.cser.accept_matrix2(D)
            lam, syn0 = A.catfinal.decode([d['fin'] for d in keep], correct=False)
            assert np.array_equal(ok, (lam == 1) & syn0 & tl & ~ps)
            rem = ~ok
            for key, bad in (('rej_ps_nonaborted', ps), ('rej_pass_rule', ~tl), ('rej_final_syn', ~syn0),
                             ('rej_lambda', lam != 1)):
                c[key] += int((rem & bad).sum())
                rem = rem & ~bad
        for s, d in zip(lines, rows):
            if d.get('nf', 0) != 0 or d.get('st') not in ('accepted', 'completed'):
                gz.write(s + '\n')

    lines = []
    with open(out) as fh:
        for line in fh:
            lines.append(line.rstrip('\n'))
            if len(lines) >= BATCH:
                flush(lines); lines = []
    if lines:
        flush(lines)
    gz.close()
    os.remove(tmp)
    os.remove(out)
    cnt = agg['agg']['counts']
    N = agg['agg']['shots']
    s = dict(name=name, noise=noise, p=float(p), seed=seed, N=N, counts=cnt, engine_seconds=te,
             analysis_seconds=time.time() - t1 - te, q=q, nfired_total=agg['agg']['nfired_total'],
             unsupported=agg['agg']['unsupported'], **c)
    assert c['rows'] == N - cnt['aborted'], (c['rows'], N, cnt)
    json.dump(s, open(tag + '.sum.json', 'w'), indent=1)
    print('seed %d: N %d aborted %d rows %d kept %d (nf0 %d/%d) Y %.6f engine %.0fs analysis %.0fs' % (
        seed, N, cnt['aborted'], c['rows'], c['kept'], c['kept_nf0'], c['rows_nf0'], c['kept'] / N, te,
        s['analysis_seconds']), flush=True)
