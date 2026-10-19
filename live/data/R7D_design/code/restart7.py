"""Catalyst-restart bookkeeping for the compact designs (R7D).  A failed catalyst preparation (engine abort at a CPREP
detector) restarts the catalyst alone while the outer code runs two more rounds, so the attempt continues.
For a pool of chunks this writes, per arm, the curve with attempts = n_total - n_CPREP (yield per outer-code attempt,
first-try statistics) and the volume V_total - V_cprep_qubit + n_CPREP * V_wait.  The cost of the waiting itself is
measured separately on the W2 circuits (outer preparation two rounds longer).
    python restart7.py <out.json> <stem glob> [...]"""
import sys, os, json, glob
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'stack7'))
import points as P
sys.path.insert(0, P.CODE['r2i'])
import r2i_table as T
out_f = sys.argv[1]
stems = P.stems_of(sys.argv[2:])
noise = P.noise_of(stems[0])
VWAIT = float(os.environ.get('R7D_VWAIT', 103 * 2.0))   # qudit-rounds of one wait: outer code + copies, two rounds (O5: 55 * 2)
ch, ncp = [], 0
for st in stems:
    r = T.load_chunk({'tag': st, 'out': st}, noise)
    if 'pass_rec' not in r or 'grow_prod' not in r or 'grow_rec' not in r or (noise == 'SD6' and 'pass_D' not in r):
        continue      # finished chunks only
    n_c = int(r.get('vol', {}).get('n_cprep', 0))
    r['n_cprep'] = n_c
    ncp += n_c
    ch.append(r)
nt = sum(r['n_total'] for r in ch)
res = dict(n_chunks=len(ch), n_total=nt, n_cprep=ncp, f_cprep=ncp / nt if nt else 0, arms={})
hasG = all('grow_prod' in r and 'grow_rec' in r for r in ch)
hasD = all('pass_D' in r for r in ch)
spec = [('pass:C', ('pass', 'C'), False)]
if hasD:
    spec.append(('pass:CD', ('pass', 'CD'), False))
if hasG:
    spec.append(('grow:ZM+C', ('grow', 'CA'), True))
for name, arm, growth in spec:
    s, b, _ = T.arm_arrays(ch, arm)
    V = T.volume(ch, arm[1] + 'R', growth, noise, 1)
    VR = (V + ncp * VWAIT) if V is not None else None
    res['arms'][name] = dict(plain=P.curve(s, b, nt, V), restart=P.curve(s, b, nt - ncp, VR))
json.dump(res, open(out_f, 'w'), indent=1)
for name, a in res['arms'].items():
    for kind in ('plain', 'restart'):
        c = a[kind]
        cells = ' '.join('Y@%g=%.4f(k%d)' % (e['target'], e['Y'], e['k']) for e in c['y_at_p'] if e['target'] in (1e-5, 3e-6, 1e-6))
        print('%-10s %-8s N %d Ymax %.4f %s' % (name, kind, c['n_total'], c['Ymax'], cells))
print('f_cprep %.4f over %d chunks' % (res['f_cprep'], len(ch)))
