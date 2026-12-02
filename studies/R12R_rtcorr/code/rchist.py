"""R12R copy of R11Y/R10A2 hist10.py with the RC catalyst estimate: for chunks with <stem>.rcest.npz the pass key of a
production row adds est_cat and its growth score is capped at -10 log10(est_cat) dB.
R10A2 copy of R8S hist8.py (stack10, env HIST_SRCDIR for variant growth dirs). Compact summary of finished chunks of one design (compact family), so that cloud and laptop pools can be merged:
per arm the score histogram of all accepted shots, the exact (score, 1 - F) of every shot with 1 - F > 1e-12, the
attempts, the catalyst-preparation aborts, and the volume of all attempts (plain and with the restart bookkeeping).
Scores are those of points.py (lower is better): pass arms est, growth arms -min(gX, gZM) in dB.  Pass-arm scores are
binned in log10, growth scores in dB, bin width W.
    STACK_GROWTH_D=11 python hist8.py <out.json> <stem glob> ...   (run where the R7D stack7 code is)"""
import sys, os, json, glob
import numpy as np
for p in ('@QCAT_ROOT@/studies/R11Y_yield/code/stack10', os.path.expanduser('~/mnt/qcat/studies/R10A_si1000g/code/stack10'),
          '@QCAT_ROOT@/studies/R10A_si1000g/code/stack10'):
    if os.path.isdir(p):
        sys.path.insert(0, p); break
import points as P
import r2i_table as T
W = 0.02
CAP = float(os.environ.get('CAP_TOTAL', '0') or 0)
out_f = sys.argv[1]
SRC = os.environ.get('HIST_SRCDIR')   # R10A2: variant growth dirs hold r2iC/r2iV/r2iG, the pass files stay in HIST_SRCDIR
stems = P.stems_of(sys.argv[2:], suffix='.r2iG.npz') if SRC else P.stems_of(sys.argv[2:])
noise = P.noise_of(stems[0])
ch, used = [], []
for st in stems:
    try:
        r = T.load_chunk({'tag': (os.path.join(SRC, os.path.basename(st)) if SRC else st), 'out': st}, noise)
    except Exception as e:
        print('skip', st, e); continue
    if 'pass_rec' not in r or 'grow_prod' not in r or 'grow_rec' not in r:
        print('skip unfinished', st); continue
    r['n_cprep'] = int(r.get('vol', {}).get('n_cprep', 0))
    _rf = (os.path.join(SRC, os.path.basename(st)) if SRC else st) + '.rcest.npz'
    if os.path.exists(_rf):
        _z = np.load(_rf); _e = _z['est'].copy()
        _cap = float(os.environ.get('RC_CAP_DB', '0') or 0)
        if _cap > 0:
            _e = np.where(_z['act'], np.maximum(_e, 10 ** (-_cap / 10)), _e)
        assert len(_e) == len(r['pass_prod']['key'])
        r['pass_prod']['key'] = r['pass_prod']['key'] + _e
        _gc = np.where(_e > 0, -10.0 * np.log10(np.maximum(_e, 1e-300)), 999.0)
        if 'grow_prod' in r:
            for _a in ('k0', 'k1'):
                r['grow_prod'][_a] = np.minimum(r['grow_prod'][_a], _gc)
    if CAP:
        # C' (deep designs' rule): a recovered shot counts only when its total pass estimate est + est_cat < CAP
        m = r['pass_rec']['key'] < CAP
        r['pass_rec'] = {k: (v[m] if hasattr(v, '__len__') and len(v) == len(m) else v) for k, v in r['pass_rec'].items()}
        r['grow_rec'] = {k: v[m] for k, v in r['grow_rec'].items()}
    ch.append(r); used.append(os.path.basename(st))
nt = sum(r['n_total'] for r in ch)
ncp = sum(r['n_cprep'] for r in ch)
res = dict(noise=noise, D=int(os.environ.get('STACK_GROWTH_D', '15')), W=W, cap_total=CAP, n_chunks=len(ch), chunks=used, n_total=nt,
           n_cprep=ncp, arms={})
spec = [('pass:C', ('pass', 'C'), False), ('grow:ZM+C', ('grow', 'CA'), True)]
if noise == 'SD6' and all('pass_D' in r for r in ch):
    spec.insert(1, ('pass:CD', ('pass', 'CD'), False))
for name, arm, growth in spec:
    s, b, _ = T.arm_arrays(ch, arm)
    fin = np.isfinite(s)
    s, b = s[fin], b[fin]
    x = np.log10(np.maximum(s, 1e-300)) if name.startswith('pass') else s
    idx = np.floor(x / W).astype(np.int64)
    u, inv, c = np.unique(idx, return_inverse=True, return_counts=True)
    kf = np.bincount(inv, weights=(b > 1e-6).astype(float), minlength=len(u))
    sb = np.bincount(inv, weights=b, minlength=len(u))
    V = T.volume(ch, arm[1], growth, noise, 1)
    VR = T.volume(ch, arm[1] + 'R', growth, noise, 1)
    # per bin: [bin, shots, failures (1 - F > 1e-6), sum of 1 - F]
    res['arms'][name] = dict(n_acc=int(len(s)), bins=[[int(a), int(n), int(k), float(v)] for a, n, k, v in zip(u, c, kf, sb)],
                             V=V, VR=VR, logscale=name.startswith('pass'))
json.dump(res, open(out_f, 'w'))
print('chunks', len(ch), 'attempts', nt, 'cprep', ncp, {k: (v['n_acc'], sum(x[2] for x in v['bins'])) for k, v in res['arms'].items()})
