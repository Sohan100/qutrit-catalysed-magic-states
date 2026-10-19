import sys, json, numpy as np
sys.path.insert(0, '/tmp/claude-0/decstudy/R7F_lowP/code')
from fam import Families
famf, pir, f, genf = sys.argv[1:5]
Fm = Families(famf, pir)
NT = []; NH = []; NX = []; st = []
for l in open(f):
    d = json.loads(l); c = Fm.counts(d.get('fl', []))
    NT.append(c['T']); NH.append(c['H']); NX.append(c['X']); st.append(d['st'])
NT = np.array(NT); NH = np.array(NH); NX = np.array(NX)
n = len(NT)
print('rows %d  mean N_T %.4f (R_T %.4f)  mean N_H %.3e (R_H %.3e)  mean N_X %.3e (R_X %.3e)  P(N_T>=1) %.4f' % (
    n, NT.mean(), Fm.R['T'], NH.mean(), Fm.R['H'], NX.mean(), Fm.R['X'], (NT > 0).mean()))
if genf != 'natural':
    g = json.load(open(genf)); beta = g['beta']
    w = np.array([Fm.weight({'X': a, 'T': b, 'H': c}, beta) for a, b, c in zip(NX, NT, NH)])
    print('IS: E_q[w] = %.4f +- %.4f  (estimates P_p(N_T>=1)); E_q[w N_T] = %.4f (estimates E_p[N_T 1{N_T>=1}] = R_T)' % (
        w.mean(), w.std() / np.sqrt(n), (w * NT).mean()))
