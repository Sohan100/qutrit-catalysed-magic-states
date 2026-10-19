"""Extract the detector lists of the recovered shots of s2qj chunks (agent R6S): for each stem, the rows listed in
<stem>.dec.npz idx_rec (in that order), from <stem>.jsonl.gz.  Output <out_dir>/<basename>.rec.npz with
idx_rec, ptr, det (CSR), s (attempt index), F (engine).
    python3 xrec.py <out_dir> <stem> [<stem> ...]"""
import gzip, json, os, sys
import numpy as np
out = sys.argv[1]
for st in sys.argv[2:]:
    o = os.path.join(out, os.path.basename(st) + '.rec.npz')
    if os.path.exists(o):
        continue
    d = np.load(st + '.dec.npz')
    idx = d['idx_rec'].astype(np.int64)
    want = {int(r): k for k, r in enumerate(idx)}
    dets = [None] * len(idx); ss = np.zeros(len(idx), np.int64); FF = np.zeros(len(idx))
    n = 0
    with gzip.open(st + '.jsonl.gz', 'rt') as fh:
        for l in fh:
            if '"fin"' not in l:
                continue
            k = want.get(n)
            if k is not None:
                x = json.loads(l)
                assert x['st'] in ('accepted', 'completed')
                dets[k] = np.array(x['det'], np.int32); ss[k] = x['s']; FF[k] = x.get('F', np.nan)
            n += 1
    assert all(x is not None for x in dets), st
    ptr = np.concatenate([[0], np.cumsum([len(x) for x in dets])]).astype(np.int64)
    np.savez_compressed(o + '.tmp.npz', idx_rec=idx, ptr=ptr, det=np.concatenate(dets) if dets else np.zeros(0, np.int32),
                        s=ss, F=FF, n_rows=n)
    os.replace(o + '.tmp.npz', o)
    print(os.path.basename(st), len(idx), 'rec rows of', n, flush=True)
