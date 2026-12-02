"""R3H: exact pooled table for set 3b compact (dev17l, dev22q) with agent R2I's own code (r2i_table.py load_chunk,
summarize, paired, unpaired; decision rules unchanged).  Instead of R2I's stratified pooling over groups, every arm is
evaluated once on all chunks of a circuit that carry the stages the arm needs (exact Y at P on the pooled shots).
Runs where the chunks are (laptop worker job), on R2I's config (cfg_laptop2.py output).
    python r3_r2i.py <cfg.json> <out.json>
"""
import json
import os
import sys

for d in ('@QCAT_ROOT@/studies/R2I_compact/code', '@QCAT_ROOT@/studies/R2I_compact/code'):
    if os.path.isdir(d):
        sys.path.insert(0, d)
import numpy as np
import r2i_table as T

ARMS = [('pass', ''), ('pass', 'C'), ('grow', ''), ('grow', 'A'), ('grow', 'C'), ('grow', 'CA')]
PAIRS = [(('pass', ''), ('pass', 'C')), (('grow', ''), ('grow', 'A')), (('grow', ''), ('grow', 'CA')),
         (('grow', 'A'), ('grow', 'CA')), (('grow', 'C'), ('grow', 'CA'))]


def supports(r, arm):
    kind, comp = arm
    if kind == 'pass':
        return 'pass_prod' in r and ('C' not in comp or 'pass_rec' in r)
    return 'grow_prod' in r and ('C' not in comp or ('grow_rec' in r and 'pass_rec' in r))


def clean(x):
    if isinstance(x, dict):
        return {k: clean(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [clean(v) for v in x]
    if isinstance(x, np.generic):
        return x.item()
    return x


def main():
    cfg = json.load(open(sys.argv[1]))
    out = {}
    for design, d in cfg['designs'].items():
        noise = d['noise']
        circ = {'B0': [c for g in ('B0a', 'B0ac', 'B0c') for c in d.get(g, [])],
                'B1': [c for g in ('B1', 'B1p') for c in d.get(g, [])]}
        res = {}
        for B, chunks in circ.items():
            loaded = []
            for c in chunks:
                try:
                    r = T.load_chunk(c, noise)
                    r['_tag'] = os.path.basename(c['tag'])
                    loaded.append(r)
                except Exception as e:
                    print('skip', c['tag'], repr(e)[:200], flush=True)
            arms = {}
            for arm in ARMS:
                ch = [r for r in loaded if supports(r, arm)]
                if not ch:
                    continue
                s = T.summarize(ch, arm, noise)
                s['chunks'] = [r['_tag'] for r in ch]
                arms['%s:%s' % arm] = s
            pr = {}
            for a0, a1 in PAIRS:
                ch = [r for r in loaded if supports(r, a0) and supports(r, a1)]
                if ch:
                    pr['%s:%s vs %s:%s' % (a0 + a1)] = dict(n_chunks=len(ch), n_total=sum(r['n_total'] for r in ch),
                                                           tests=T.paired(ch, a0, a1))
            res[B] = dict(n_chunks=len(loaded), arms=arms, paired=pr)
            print(design, B, len(loaded), {k: (v['n_total'], len(v['chunks'])) for k, v in arms.items()}, flush=True)
        if 'B0' in res and 'B1' in res:
            res['B1 vs B0'] = {a: T.unpaired(res['B0']['arms'][a], res['B1']['arms'][a])
                               for a in res['B0']['arms'] if a in res['B1']['arms']}
        out[design] = res
    json.dump(clean(out), open(sys.argv[2], 'w'), indent=1, default=lambda x: None)
    print('done')


if __name__ == '__main__':
    main()
