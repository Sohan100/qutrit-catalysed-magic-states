# Fast loader for engine shot files (jsonl or jsonl.gz): completed rows only (as SoftAnalyzer.load keeps them).
import gzip, json, os, re, glob
import numpy as np

def open_any(path):
    if path.endswith('.gz'):
        return gzip.open(path, 'rt')
    if not os.path.exists(path) and os.path.exists(path + '.gz'):
        return gzip.open(path + '.gz', 'rt')
    return open(path)

def load_rows(path, ndet, nout):
    rows = []
    with open_any(path) as fh:
        for l in fh:
            d = json.loads(l)
            if d.get('st') in ('accepted', 'completed') and 'fin' in d:
                rows.append(d)
    S = len(rows)
    D = np.zeros((S, ndet), dtype=np.uint8)
    fx = np.zeros((S, nout), dtype=np.uint8)
    fz = np.zeros_like(fx)
    psi = np.zeros((S, 2), dtype=complex)
    lam = np.zeros(S, dtype=np.int64)
    fs0 = np.zeros(S, dtype=np.int64)
    Feng = np.zeros(S)
    sidx = np.zeros(S, dtype=np.int64)
    fin = []
    for i, d in enumerate(rows):
        det = d.get('det', [])
        if det:
            D[i, det] = 1
        fx[i] = [int(ch) for ch in d['fx']] if isinstance(d['fx'], str) else d['fx']
        fz[i] = [int(ch) for ch in d['fz']] if isinstance(d['fz'], str) else d['fz']
        p = d['psi']
        psi[i] = [p[0] + 1j * p[1], p[2] + 1j * p[3]]
        lam[i] = d.get('lam', -1)
        fs0[i] = d.get('fs0', -1)
        Feng[i] = d.get('F', np.nan)
        sidx[i] = d['s']
        fin.append(d['fin'])
    return dict(D=D, fx=fx, fz=fz, psi=psi, lam=lam, fs0=fs0, Feng=Feng, s=sidx, fin=fin)

def chunks(dirs, name, noise, p):
    out = []
    for d in dirs:
        for f in sorted(glob.glob('%s/%s.%s.%s.s*.engine.json' % (d, name, noise, p))):
            stem = f[:-len('.engine.json')]
            js = stem + '.jsonl.gz' if os.path.exists(stem + '.jsonl.gz') else (stem + '.jsonl' if os.path.exists(stem + '.jsonl') else None)
            if js is None:
                continue
            seed = int(re.search(r'\.s(\d+)$', stem).group(1))
            nt = int(json.load(open(f))['agg']['shots'])
            out.append(dict(stem=stem, jsonl=js, seed=seed, n_total=nt, eng=json.load(open(f))['agg']))
    return out
