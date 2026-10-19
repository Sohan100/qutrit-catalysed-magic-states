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
    """streaming loader (agent R2J_steane): keeps only the arrays, not the parsed rows"""
    dets, fxs, fzs, psis, lams, fs0s, Fs, ss, fin = [], [], [], [], [], [], [], [], []
    with open_any(path) as fh:
        for l in fh:
            d = json.loads(l)
            if d.get('st') in ('accepted', 'completed') and 'fin' in d:
                dets.append(np.array(d.get('det', []), dtype=np.int32))
                fxs.append(d['fx'] if isinstance(d['fx'], str) else ''.join(str(int(x)) for x in d['fx']))
                fzs.append(d['fz'] if isinstance(d['fz'], str) else ''.join(str(int(x)) for x in d['fz']))
                p = d['psi']
                psis.append((p[0] + 1j * p[1], p[2] + 1j * p[3]))
                lams.append(d.get('lam', -1)); fs0s.append(d.get('fs0', -1)); Fs.append(d.get('F', np.nan))
                ss.append(d['s']); fin.append(d['fin'])
    S = len(dets)
    D = np.zeros((S, ndet), dtype=np.uint8)
    for i, x in enumerate(dets):
        if len(x):
            D[i, x] = 1
    del dets
    fx = np.frombuffer(''.join(fxs).encode(), dtype=np.uint8).reshape(S, nout) - 48 if S else np.zeros((0, nout), np.uint8)
    fz = np.frombuffer(''.join(fzs).encode(), dtype=np.uint8).reshape(S, nout) - 48 if S else np.zeros((0, nout), np.uint8)
    return dict(D=D, fx=fx.astype(np.uint8), fz=fz.astype(np.uint8), psi=np.array(psis, dtype=complex).reshape(S, 2),
                lam=np.array(lams, dtype=np.int64), fs0=np.array(fs0s, dtype=np.int64), Feng=np.array(Fs, dtype=float),
                s=np.array(ss, dtype=np.int64), fin=fin)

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


def load_rows_sel(path, ndet, nout, keep):
    """as load_rows, but only the completed rows whose row index (position among completed rows) is in keep; the
    result's arrays are in increasing row order, with 'row' holding the row indices (agent R3S, low memory)"""
    keep = set(int(x) for x in keep)
    dets, fxs, fzs, psis, ss, rows = [], [], [], [], [], []
    n = 0
    with open_any(path) as fh:
        for l in fh:
            if '"fin"' not in l:
                continue
            d = json.loads(l)
            if d.get('st') in ('accepted', 'completed') and 'fin' in d:
                if n in keep:
                    dets.append(np.array(d.get('det', []), dtype=np.int32))
                    fxs.append(d['fx'] if isinstance(d['fx'], str) else ''.join(str(int(x)) for x in d['fx']))
                    fzs.append(d['fz'] if isinstance(d['fz'], str) else ''.join(str(int(x)) for x in d['fz']))
                    p = d['psi']
                    psis.append((p[0] + 1j * p[1], p[2] + 1j * p[3]))
                    ss.append(d['s']); rows.append(n)
                n += 1
    S = len(dets)
    D = np.zeros((S, ndet), dtype=np.uint8)
    for i, x in enumerate(dets):
        if len(x):
            D[i, x] = 1
    fx = np.frombuffer(''.join(fxs).encode(), dtype=np.uint8).reshape(S, nout) - 48 if S else np.zeros((0, nout), np.uint8)
    fz = np.frombuffer(''.join(fzs).encode(), dtype=np.uint8).reshape(S, nout) - 48 if S else np.zeros((0, nout), np.uint8)
    return dict(D=D, fx=fx.astype(np.uint8), fz=fz.astype(np.uint8), psi=np.array(psis, dtype=complex).reshape(S, 2),
                s=np.array(ss, dtype=np.int64), row=np.array(rows, dtype=np.int64), n_rows=n)
