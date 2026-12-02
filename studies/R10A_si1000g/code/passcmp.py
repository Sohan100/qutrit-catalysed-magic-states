"""R10A2: pass-level (pass:C, ideal final round) summary of chunks: Ymax, failures at fixed yields, Y at P.
    STACK_GROWTH_D=11 python3 passcmp.py <label> <stem> [<stem> ...]"""
import sys, os, json
import numpy as np
sys.path.insert(0, '@QCAT_ROOT@/studies/R10A_si1000g/code/stack10')
import r2i_table as T
lab = sys.argv[1]; S = []; B = []; N = 0; nprod = nrec = 0
for st in sys.argv[2:]:
    r = T.load_chunk({'tag': st, 'out': st}, 'SI1000')
    N += r['n_total']; S += [r['pass_prod']['key'], r['pass_rec']['key']]; B += [r['pass_prod']['bad'], r['pass_rec']['bad']]
    nprod += len(r['pass_prod']['key']); nrec += len(r['pass_rec']['key'])
s = np.concatenate(S); b = np.concatenate(B) > 1e-6
o = np.argsort(s, kind='stable'); cb = np.cumsum(b[o])
row = ' '.join('Y%.2f:k%d' % (y, cb[int(y * N) - 1]) for y in (0.30, 0.35, 0.38, 0.40, 0.42, 0.44, 0.46, 0.48) if int(y * N) <= len(s))
print('%-8s N %d Ymax %.4f (prod %.4f rec %.4f) k_all %d | %s' % (lab, N, len(s) / N, nprod / N, nrec / N, int(b.sum()), row))
