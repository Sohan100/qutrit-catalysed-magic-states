# Reduce a failing forced shot to a minimal fault subset that still fails at est <= theta (agent R7F_lowP).
# Every candidate subset runs M times (fresh random ideal outcomes) on the noiseless twin of the circuit and is decoded
# by dec_is.py (production pass of set 3b, frozen transient table). Greedy: drop one fault at a time, qubit faults
# first, keep a drop when some run still fails with est <= theta.
#   python3 reduce.py <twin pir> <decoder pir> <q> <f1.json> <fails.jsonl> <row index> <theta> <M> <workdir>
import sys, json, os, subprocess
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fam import locmap
twin, dpir, q, f1, failf, ri, theta, M, wd = sys.argv[1:10]
ri = int(ri); theta = float(theta); M = int(M)
os.makedirs(wd, exist_ok=True)
E = '@QCAT_ROOT@/root/home/claude/work/protosim/engine/protosim_v9'
CODE = os.path.dirname(os.path.abspath(__file__))
lm = locmap(dpir)
row = [json.loads(l) for l in open(failf)][ri]
fl = [tuple(x) for x in row['fl']]
def ar(loc):
    return 2 if lm[loc][1] in ('QDEP2', 'TDEP2', 'HDEP2') else 1
def run(subsets, tag):
    ff = os.path.join(wd, tag + '.force')
    with open(ff, 'w') as f:
        for S in subsets:
            for x in S:
                f.write('@%d %s\n' % (x[0], ' '.join(str(v) for v in x[1:1 + 2 * ar(x[0])])))
            f.write('%\n')
    out = os.path.join(wd, tag + '.jsonl')
    subprocess.run([E, twin, 'direct', 'shots=%d' % (len(subsets) * M), 'seed=%d' % (abs(hash(tag)) % 10 ** 6 + 1), 'abort=1',
                    'forcemulti=' + ff, 'per=%d' % M, 'out=' + out], check=True, stdout=subprocess.DEVNULL)
    subprocess.run(['python3', CODE + '/dec_is.py', dpir, out, q, f1, out + '.npz'], check=True, stdout=subprocess.DEVNULL,
                   cwd='@QCAT_ROOT@/root/home/claude/work/protosim')
    z = np.load(out + '.npz')
    okrows = z['s'][z['ok']]; F = z['F']; est = z['est']
    res = []
    for j in range(len(subsets)):
        m = (okrows // M) == j
        bad = (1 - F[m] > 1e-6)
        good = bad & (est[m] <= theta)
        res.append((int(m.sum()), int(bad.sum()), int(good.sum()), float(est[m][bad].min()) if bad.any() else None))
    for f in (ff, out):
        os.remove(f)
    return res
cur = list(fl)
r0 = run([cur], 'full')[0]
print('full set: %d faults, accepted %d/%d, failures %d, at est<=%.1e %d, min failing est %s' % (len(cur), r0[0], M, r0[1], theta, r0[2], r0[3]), flush=True)
order = sorted(range(len(cur)), key=lambda i: (0 if lm[cur[i][0]][1].startswith('Q') else 1, i))
changed = True; rnd = 0
while changed:
    changed = False; rnd += 1
    cands = [[x for j, x in enumerate(cur) if j != i] for i in range(len(cur))]
    res = run(cands, 'r%d' % rnd)
    # drop the qubit faults first, then the others, one per round (the first candidate that keeps a failure)
    pri = sorted(range(len(cur)), key=lambda i: (0 if lm[cur[i][0]][1].startswith('Q') else 1, -(res[i][2])))
    for i in pri:
        if res[i][2] > 0:
            print('  round %d: drop loc %d %s (%d of %d runs fail at est<=theta, min est %.2e)' % (rnd, cur[i][0], lm[cur[i][0]][1], res[i][2], M, res[i][3]), flush=True)
            cur = cands[i]; changed = True
            break
print('minimal set (%d faults):' % len(cur))
for x in cur:
    t, op, tg, r = lm[x[0]]
    print('  loc %d tick %d %s %s p %s' % (x[0], t, op, tg, list(x[1:])))
json.dump({'row': ri, 'est': row['est'], 'theta': theta, 'k_min': len(cur), 'faults': cur}, open(os.path.join(wd, 'min_%d.json' % ri), 'w'))
