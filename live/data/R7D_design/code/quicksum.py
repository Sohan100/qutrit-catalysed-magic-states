"""Pass-level summary of quick chunks: aborts by stage, production-accepted and C-recovered fractions, and the yield
at decoder-estimate cuts (est = 0.75 pwX + pwZ, + est_cat for recovered shots).  Failures are counted from F."""
import sys, json, glob, os
import numpy as np
for stem in sys.argv[1:]:
    eng = json.load(open(stem + '.engine.json'))['agg']
    n = eng['shots']
    pir = glob.glob(os.path.join(os.path.dirname(os.path.abspath(stem)), os.path.basename(stem).split('.')[0] + '_*_0.001.pir'))[0]
    meta = json.load(open(pir[:-4] + '.meta.json'))
    st = {}
    for t, g in zip(meta['det_tick'], meta['det_tags']):
        if 'PS' in g:
            for s in ('CPREP', 'CPF', 'FLAG'):
                if s in g:
                    st[t] = s
    ab = {}
    for t, c in eng['abort_hist'].items():
        k = st.get(int(t), 'other'); ab[k] = ab.get(k, 0) + c
    z = np.load(glob.glob(stem + '.jsonl.q*.npz')[0])
    est = 0.75 * z['pwX'] + z['pwZ']; bad = (1 - z['F']) > 1e-6
    c = np.load(stem + '.r2iC.npz')
    erec = 0.75 * c['pwX'] + c['pwZ'] + c['est_cat'] if 'idx_rec' in c.files else np.zeros(0)
    brec = (1 - c['F']) > 1e-6 if 'idx_rec' in c.files else np.zeros(0, bool)
    E = np.concatenate([est, erec]); B = np.concatenate([bad, brec])
    row = dict(n=n, **{('ab_' + k): round(v / n, 4) for k, v in ab.items()}, prod=round(len(est) / n, 4), rec=round(len(erec) / n, 4),
               Ymax=round(len(E) / n, 4), k_all=int(B.sum()))
    for t in (1e-4, 1e-5, 1e-6):
        s = E <= t
        row['Y_est%g' % t] = round(s.sum() / n, 4); row['k_est%g' % t] = int(B[s].sum())
    print(os.path.basename(stem), json.dumps(row))
