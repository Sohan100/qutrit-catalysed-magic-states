"""LADDER exact: find the kept failures of a point at cut u >= U in the production chunks, replay their chunks with the
production engine and seed (logf=1, so the shots are identical and carry their fault lists), decode as t60t does (f1
fitted on the chunk), and check that the replayed failure has the npz's F and scores.

    python3 six.py <name> <noise> <U> <out json> <p> [<p> ...]
"""
import glob, json, math, os, subprocess, sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from dec import Dec  # noqa: E402

B = '@QCAT_ROOT@'
ENG = B + '/studies/R12R_rtcorr/engine/protosim_r12'
X = B + '/studies/LADDER/exact'
name, noise, U, outp = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
ps = sys.argv[5:]
res = []
for p in ps:
    W = '%s/studies/LADDER/out/%s_%s_%s' % (B, name, noise, p)
    pir = '%s/studies/LADDER/pir/%s/%s_%s_%s.pir' % (B, name, name, noise, p)
    cut = U * 10 * math.log10(1 / float(p))
    for ej in sorted(glob.glob(W + '/*.engine.json')):
        stem = ej[:-len('.engine.json')]
        npz = glob.glob(stem + '.jsonl.q*.npz')
        if not npz:
            continue
        d = np.load(npz[0])
        g = np.minimum(d['gX'], d['gZ'])
        hit = np.flatnonzero((1 - d['F'] > 1e-6) & (g >= cut))
        if not len(hit):
            continue
        q = float(npz[0].split('.jsonl.q')[1][:-4])
        seed = int(stem.rsplit('.s', 1)[1])
        shots = json.load(open(ej))['agg']['shots']
        print('p', p, 'chunk seed', seed, 'rows', hit.tolist(), 'g', g[hit].tolist(), 'F', d['F'][hit].tolist(), flush=True)
        tmp = '%s/runs/six/replay.%s.%d.jsonl' % (X, p, seed)
        subprocess.check_call([ENG, pir, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1', 'out=' + tmp,
                               'logf=1'], stdout=subprocess.DEVNULL)
        rows = [json.loads(l) for l in open(tmp)]
        D = Dec(pir, q)
        f1 = '%s/runs/six/f1_%s_%s_%s_s%d.json' % (X, name, noise, p, seed)
        D.fit_f1(rows, f1)
        D2 = Dec(pir, q, f1)
        keep, r = D2.run(rows)
        assert len(r['sel']) == len(d['F']), ('kept rows differ', len(r['sel']), len(d['F']))
        for i in hit:
            row = keep[r['sel'][i]]
            ok = abs(r['F'][i] - d['F'][i]) < 1e-9 and abs(r['gX'][i] - d['gX'][i]) < 1e-6 and abs(r['gZ'][i] - d['gZ'][i]) < 1e-6
            res.append(dict(p=p, pir=pir, q=q, f1=f1, seed=seed, npz_row=int(i), s=row['s'], F=float(r['F'][i]),
                            gX=float(r['gX'][i]), gZ=float(r['gZ'][i]), g=float(min(r['gX'][i], r['gZ'][i])),
                            reproduced=bool(ok), nf=row['nf'], fl=row['fl'], det=row['det']))
            print('   row', int(i), 'shot', row['s'], 'reproduced', ok, 'nf', row['nf'], flush=True)
        os.remove(tmp)
json.dump(res, open(outp, 'w'), indent=1)
print('found', len(res))
