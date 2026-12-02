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
    """streamed version (R2M_deep, cloud memory): same rows, order and fields as the original list-based loader"""
    dets, fxs, fzs, psis, lams, fs0s, Fs, ss, fin = [], [], [], [], [], [], [], [], []
    with open_any(path) as fh:
        for l in fh:
            d = json.loads(l)
            if not (d.get('st') in ('accepted', 'completed') and 'fin' in d):
                continue
            dets.append(np.asarray(d.get('det', []), dtype=np.int32))
            fxs.append(np.frombuffer(d['fx'].encode(), dtype=np.uint8) - 48 if isinstance(d['fx'], str) else np.asarray(d['fx'], np.uint8))
            fzs.append(np.frombuffer(d['fz'].encode(), dtype=np.uint8) - 48 if isinstance(d['fz'], str) else np.asarray(d['fz'], np.uint8))
            p = d['psi']
            psis.append((p[0] + 1j * p[1], p[2] + 1j * p[3]))
            lams.append(d.get('lam', -1)); fs0s.append(d.get('fs0', -1)); Fs.append(d.get('F', np.nan)); ss.append(d['s'])
            fin.append(d['fin'])
    S = len(dets)
    D = np.zeros((S, ndet), dtype=np.uint8)
    for i, dd in enumerate(dets):
        if len(dd):
            D[i, dd] = 1
    fx = np.array(fxs, dtype=np.uint8).reshape(S, nout); fz = np.array(fzs, dtype=np.uint8).reshape(S, nout)
    psi = np.array(psis, dtype=complex).reshape(S, 2)
    return dict(D=D, fx=fx, fz=fz, psi=psi, lam=np.array(lams, dtype=np.int64), fs0=np.array(fs0s, dtype=np.int64),
                Feng=np.array(Fs, dtype=float), s=np.array(ss, dtype=np.int64), fin=fin)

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
