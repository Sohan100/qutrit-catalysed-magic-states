"""Per-sector breakdown of matching vs production on the pass alone: hybrid decoders (X from one, Z from the other).
    python3 cmp_sector.py dev17l SI1000 0.001 chunk_index out.npz"""
import os, sys, time, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C, passdec, cmp_pass
from post.decoders import fidelity
name, noise, p, ci, outp = sys.argv[1], sys.argv[2], sys.argv[3], int(sys.argv[4]), sys.argv[5]
pir = C.pir_path(name, noise, p); kind = C.DESIGNS[name][1]
tag, nt, npz, q = C.chunks(name, noise, p)[ci]
jl, tmp = C.plain_jsonl(tag)
try:
    A, sh = passdec.load_pass(pir, jl, float(q))
finally:
    if tmp: os.remove(jl)
t0 = time.time()
r = passdec.production_decode(A, sh, pir, float(q), kind)
mt = cmp_pass.matching_decode(A, sh, r['idx'])
idx = r['idx']; fx, fz, psi = sh['fx'][idx], sh['fz'][idx], sh['psi'][idx]
a0 = fx[:, A.zbar_pos].sum(axis=1) % 2; b0 = fz[:, A.xbar_pos].sum(axis=1) % 2
F_pp = fidelity(psi, a0 ^ r['pX'], b0 ^ r['pZ'])
F_mm = fidelity(psi, a0 ^ mt['pX'], b0 ^ mt['pZ'])
F_pm = fidelity(psi, a0 ^ r['pX'], b0 ^ mt['pZ'])   # production X, matching Z
F_mp = fidelity(psi, a0 ^ mt['pX'], b0 ^ r['pZ'])   # matching X, production Z
np.savez(outp, n_total=nt, F_pp=F_pp, F_mm=F_mm, F_pm=F_pm, F_mp=F_mp, gXp=r['gX'], gZp=r['gZ'], pwX=r['pwX'], pwZ=r['pwZ'],
         gXm=mt['gX'], gZm=mt['gZ'], pXp=r['pX'], pZp=r['pZ'], pXm=mt['pX'], pZm=mt['pZ'])
print('%.0fs; decisions differ X %d Z %d of %d' % (time.time() - t0, (r['pX'] != mt['pX']).sum(), (r['pZ'] != mt['pZ']).sum(), len(idx)))
for lab, F, gx, gz in (('prod X + prod Z', F_pp, r['gX'], r['gZ']), ('match X + match Z', F_mm, mt['gX'], mt['gZ']),
                       ('prod X + match Z', F_pm, r['gX'], mt['gZ']), ('match X + prod Z', F_mp, mt['gX'], r['gZ'])):
    rows = cmp_pass.at_yields(np.minimum(gx, gz), 1 - F, nt)
    print('%-18s fails at gap 0: %4d | ' % (lab, (1 - F > 1e-6).sum()) + ' '.join('Y%.2f:k%d' % (x['Y'], x['k']) for x in rows if x))
