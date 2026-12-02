# table config v2 for the laptop data (agent R2I; copy of cfg_laptop.py, B0a and B0ac disjoint), run in the laptop's Linux sandbox from $HOME/w (C: links to the mount)
#   B0a  = A's held-out chunks (production circuits): production pass (t60t), production growth and ZM (A's out2 npz)
#   B0ac = the same chunks with the R2I C stage and recovered-shot growth (R2I_compact/boff), when both exist
#   B0c  = C's round-1 laptop held-out chunks (production circuits, t60t + C v3 candidate npz): pass arms
#   B1   = R2I B-circuit chunks with the C stage and the growth stage;  B1p = B-circuit chunks with the C stage only
import glob, json, os, sys
H = '@QCAT_ROOT@/studies'
R = H + '/R2I_compact'
cfg = {'designs': {'dev17l': {'noise': 'SI1000'}, 'dev22q': {'noise': 'SD6'}}}
for d in cfg['designs']:
    for g in ('B0a', 'B0ac', 'B0c', 'B1', 'B1p'):
        cfg['designs'][d][g] = []


def valid(f, key):
    try:
        import numpy as np
        return key in np.load(f).files
    except Exception:
        return False


for ej in sorted(glob.glob(H + '/A_growth3/heldout/*.engine.json')):
    stem = os.path.basename(ej)[:-len('.engine.json')]
    d = stem.split('.')[0]
    tag = H + '/A_growth3/heldout/' + stem
    out = R + '/boff/' + stem
    a = H + '/A_growth3/out2/' + stem + '.cand.npz'
    if not glob.glob(tag + '.jsonl.q*.npz') or not os.path.exists(a):
        continue
    # v2: a chunk sits in exactly one of B0a (no C stage) and B0ac (C stage and recovered growth), so the two
    # groups pool into B0 without counting a shot twice
    if valid(out + '.r2iC.npz', 'idx_ok') and valid(out + '.r2iG.npz', 'n_total'):
        cfg['designs'][d]['B0ac'].append({'tag': tag, 'agrowth': a, 'out': out})
    else:
        cfg['designs'][d]['B0a'].append({'tag': tag, 'agrowth': a, 'out': out, 'noC': True})
for ej in sorted(glob.glob(H + '/C_catrule/heldout/dev*.engine.json')):
    stem = os.path.basename(ej)[:-len('.engine.json')]
    d = stem.split('.')[0]
    tag = H + '/C_catrule/heldout/' + stem
    cn = tag + '.cand.npz'
    if d not in cfg['designs'] or not glob.glob(tag + '.jsonl.q*.npz') or not valid(cn, 'idx_ok'):
        continue
    cfg['designs'][d]['B0c'].append({'tag': tag, 'cnpz': cn, 'out': R + '/boffc/' + stem})
for ej in sorted(glob.glob(R + '/rx/*.engine.json')):
    stem = ej[:-len('.engine.json')]
    d = 'dev17l' if 'dev17lrx' in stem else 'dev22q'
    if not glob.glob(stem + '.jsonl.q*.npz') or not valid(stem + '.r2iC.npz', 'idx_ok'):
        continue
    if valid(stem + '.r2iG.npz', 'p_F'):
        cfg['designs'][d]['B1'].append({'tag': stem})
    else:
        cfg['designs'][d]['B1p'].append({'tag': stem})
json.dump(cfg, open(sys.argv[1], 'w'), indent=1)
print({d: {b: len(v[b]) for b in v if b.startswith('B')} for d, v in cfg['designs'].items()})
