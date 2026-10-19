# Draw forced cores from a mixture of families (fam.py) and write an engine forcemulti file (one core per shot).
#   python isgen.py <fam.json> <pir> <n> <seed> <beta: X=0.3,H=0.4,T=0.3> <out prefix>
# Writes <out>.force (forcemulti, cores separated by '%') and <out>.cores.jsonl ({"m": family, "f": [[loc,p0..p3],..]}).
import sys, json, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fam_r7h import Families
famf, pir, n, seed, beta, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5], sys.argv[6]
B = {kv.split('=')[0]: float(kv.split('=')[1]) for kv in beta.split(',')}
Fm = Families(famf, pir)
rng = np.random.default_rng(seed)
names = [m for m in ('X', 'XA', 'H', 'H2', 'HX', 'T', 'P', 'S', 'Q4', 'Q5') if B.get(m, 0) > 0]
pb = np.array([B[m] for m in names]); pb /= pb.sum()
draw = {'X': Fm.sample_X, 'H': Fm.sample_H, 'H2': Fm.sample_H2, 'HX': Fm.sample_HX, 'XA': Fm.sample_XA, 'T': Fm.sample_T, 'P': Fm.sample_P, 'S': Fm.sample_S, 'Q4': Fm.sample_Q4, 'Q5': Fm.sample_Q5}
with open(out + '.force', 'w') as ff, open(out + '.cores.jsonl', 'w') as fc:
    for i in range(n):
        m = names[rng.choice(len(names), p=pb)]
        core = draw[m](rng)
        for f in core:
            ar = 2 if Fm.lm[f[0]][1] in ('QDEP2', 'TDEP2', 'HDEP2') else 1
            ff.write('@%d %s\n' % (f[0], ' '.join(str(v) for v in f[1:1 + 2 * ar])))
        ff.write('%\n')
        fc.write(json.dumps({'m': m, 'f': core}) + '\n')
json.dump({'beta': {m: float(B[m]) / sum(B[x] for x in names) for m in names}, 'R': Fm.R, 'n': n, 'seed': seed,
           'fam': famf, 'pir': pir}, open(out + '.gen.json', 'w'))
print('wrote', n, 'cores')
