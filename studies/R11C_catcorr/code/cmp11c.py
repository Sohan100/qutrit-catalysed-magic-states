"""Pass-arm comparison of the correction-mode catalyst (s8c) with s8f (R11C_catcorr).

    python cmp11c.py '<s8c stem glob>[;<s8L stem glob>...]' '<s8f stem glob>' [out.json]

A stem is a chunk path without extension, e.g. @QCAT_ROOT@/studies/R11C_catcorr/out/s8c_0.001/s8crx.SD6.0.001.s111001.
Arms, all per attempt (every engine abort counted, as R9V's rules ask), scored by the decoder's own estimate
est = 0.75 pwX + pwZ (lower is better), cut only between distinct scores (tie-safe):
  s8c  corr   corrected lambda = 1, Z sector with the catalyst transients (t60c npz: pwZ, F)
       corr0  the same without the transients (pwZ0, F0), for reference
  s8f  rule   the two-strikes catalyst rule (t60t npz)
       rule+C with the catalyst-posterior rescue (r2iC npz)
Failures count 1 - F > 1e-6 from the exact engine record; P = mean infidelity of the kept shots; 90% upper limit P90
from the failure count (chi-square); V/out = qudit-rounds per attempt / Y (r2iV json)."""
import glob
import json
import os
import sys

import numpy as np
from scipy.stats import chi2

for _p in ('@QCAT_ROOT@/studies/R7D_design/code/stack7',):
    if _p not in sys.path:
        sys.path.insert(0, _p)
os.environ.setdefault('STACK_GROWTH_D', '11')
import r2i_table as T  # noqa: E402

PS = (1e-4, 3e-5, 1e-5, 3e-6, 1e-6)


def stems(pat):
    return sorted(p[:-len('.engine.json')] for p in glob.glob(pat + '.engine.json'))


def load_s8c(pat):
    arms = {'corr': ([], []), 'corr0': ([], [])}
    nt = 0
    vol = 0.0
    nchunk = 0
    for st in stems(pat):
        npz = sorted(glob.glob(st + '.jsonl.q*.npz'))
        if not npz or not os.path.exists(st + '.r2iV.json'):
            continue
        z = np.load(npz[0])
        v = json.load(open(st + '.r2iV.json'))
        nt += v['n_total']
        vol += v['V_ab'] + v['V_rows_full']
        arms['corr'][0].append(0.75 * z['pwX'] + z['pwZ']); arms['corr'][1].append(1 - z['F'])
        arms['corr0'][0].append(0.75 * z['pwX'] + z['pwZ0']); arms['corr0'][1].append(1 - z['F0'])
        nchunk += 1
    out = {k: (np.concatenate(s) if s else np.zeros(0), np.clip(np.concatenate(b), 0, None) if b else np.zeros(0))
           for k, (s, b) in arms.items()}
    return out, nt, vol / max(nt, 1), nchunk


def load_s8f(pat):
    ch = []
    for st in stems(pat):
        try:
            r = T.load_chunk({'tag': st, 'out': st}, 'SD6')
        except Exception as e:
            print('skip', st, e)
            continue
        if 'pass_rec' in r and 'vol' in r:
            ch.append(r)
    nt = sum(r['n_total'] for r in ch)
    # production rule: a finished attempt stops at its two-strikes rejection (V_rows_tl2); the rescue needs the
    # whole catalyst history, so a finished attempt runs to the end (V_rows_full)
    v_rule = sum(r['vol']['V_ab'] + r['vol']['V_rows_tl2'] for r in ch) / max(nt, 1)
    v_resc = sum(r['vol']['V_ab'] + r['vol']['V_rows_full'] for r in ch) / max(nt, 1)
    out = {}
    for name, arm in (('rule', ('pass', '')), ('rule+C', ('pass', 'C'))):
        s, b, _ = T.arm_arrays(ch, arm)
        fin = np.isfinite(s)
        out[name] = (s[fin], b[fin])
    return out, nt, {'rule': v_rule, 'rule+C': v_resc}, len(ch)


def y_at(score, bad, nt, P):
    """largest tie-safe kept set with mean infidelity <= P: (Y, failures, P90)"""
    if not len(score):
        return 0.0, 0, float('nan')
    o = np.argsort(score, kind='stable')
    s, b = score[o], bad[o]
    cum = np.cumsum(b) / np.arange(1, len(b) + 1)
    edge = np.r_[s[1:] != s[:-1], True]
    okk = np.flatnonzero(edge & (cum <= P))
    if not len(okk):
        return 0.0, 0, float('nan')
    n = okk[-1] + 1
    k = int((b[:n] > 1e-6).sum())
    return n / nt, k, 0.5 * chi2.ppf(0.9, 2 * (k + 1)) / n


res = {}
rows = []
for pat in sys.argv[1].split(';'):
    # one or more correction-mode designs, ';'-separated globs; label from the chunk stem (s8crx -> s8c)
    st0 = stems(pat)
    lab = os.path.basename(st0[0]).split('.')[0][:-2] if st0 else 'corr'
    c_arms, c_nt, c_v, c_n = load_s8c(pat)
    for k in ('corr', 'corr0'):
        rows.append(('%s %s' % (lab, k), c_arms[k], c_nt, c_v, c_n))
f_arms, f_nt, f_v, f_n = load_s8f(sys.argv[2])
for k in ('rule', 'rule+C'):
    rows.append(('s8f ' + k, f_arms[k], f_nt, f_v[k], f_n))
print('%-12s %7s %9s %6s  %s' % ('arm', 'chunks', 'attempts', 'Ymax', '   '.join('Y@%g (k, P90, V/out)' % P for P in PS)))
for name, (s, b), nt, v, n in rows:
    cells = []
    res[name] = dict(chunks=n, attempts=nt, V_attempt=v, Ymax=len(s) / max(nt, 1), points={})
    for P in PS:
        y, k, p90 = y_at(s, b, nt, P)
        res[name]['points'][str(P)] = dict(Y=y, k=k, P90=p90, V_out=(v / y if y else None))
        cells.append('%.4f (%d, %.1e, %s)' % (y, k, p90, ('%.0f' % (v / y)) if y else '-'))
    print('%-12s %7d %9d %6.4f  %s' % (name, n, nt, len(s) / max(nt, 1), '   '.join(cells)))
if len(sys.argv) > 3:
    json.dump(res, open(sys.argv[3], 'w'), indent=1)
