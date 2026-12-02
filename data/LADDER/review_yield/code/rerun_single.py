"""Check 2b of the yield review: rerun the single-fault census with a new seed and our own bookkeeping.

    python3 rerun_single.py <name> <noise> <samples> <seed>

Engine `single` mode (dump=1, abort=0) at p = 1e-3, production acceptance (SoftAnalyzer.load) on every shot.
Location rates come from our own reading of the PIR noise lines. The number of Paulis per location is the number of
distinct k the engine enumerates for it. B = sum_f (rate_l / n_l) / p * rejected fraction. We compare fault by fault
with census/res/<name>_<noise>.faults.npz. Writes review_yield/rerun_single_<name>_<noise>.json."""
import json, os, subprocess, sys, time
from collections import defaultdict
import numpy as np

BASE = '@QCAT_ROOT@'
P = BASE + '/root/home/claude/work/protosim'
ENG = BASE + '/data/R12R_rtcorr/engine/protosim_r12'
R = BASE + '/data/LADDER/review_yield'
CEN = BASE + '/data/LADDER/census'
NOISE = {'QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2'}
AR2 = {'QDEP2', 'TDEP2', 'HDEP2'}
os.chdir(P)
sys.path.insert(0, P)
from post.soft import SoftAnalyzer  # noqa: E402

name, noise, samples, seed = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
pdot = 1e-3
pir = '%s/data/LADDER/pir/%s/%s_%s_0.001.pir' % (BASE, name, name, noise)
q = {'SD6': 9e-5, 'SI1000': 1.4e-5}[noise]
rate, opof = [], []
for line in open(pir):
    f = line.split()
    if f and f[0] in NOISE:
        nl = (len(f) - 2) // (2 if f[0] in AR2 else 1)
        rate += [float(f[1])] * nl
        opof += [f[0]] * nl
t0 = time.time()
A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=q, rej_mode='mark')
out = '%s/single_%s_%s.s%d.jsonl' % (R, name, noise, seed)
r = subprocess.run([ENG, pir, 'single', 'samples=%d' % samples, 'dump=1', 'abort=0', 'seed=%d' % seed, 'out=' + out],
                   capture_output=True, text=True, check=True)
agg = json.loads(r.stdout)
te = time.time() - t0
nsh = defaultdict(int); nrej = defaultdict(int)
paulis = defaultdict(set)
st_count = defaultdict(int)


def flush(heads, shots):
    tmp = out + '.batch'
    with open(tmp, 'w') as fh:
        fh.write('\n'.join(shots) + '\n')
    sh = A.load(tmp)
    os.remove(tmp)
    j = 0
    for h, s in zip(heads, shots):
        d = json.loads(s)
        st_count[d.get('st')] += 1
        good = d.get('st') in ('accepted', 'completed') and 'fin' in d
        acc = bool(sh['ok'][j]) if good else False
        j += good
        f = (h['loc'], h['k'])
        nsh[f] += 1
        nrej[f] += (not acc)
        paulis[h['loc']].add((h['k'], tuple(h['p'])))
        assert h['op'] == opof[h['loc']]
    assert j == len(sh['ok'])


heads, shots = [], []
with open(out) as fh:
    for line in fh:
        i = line.index(',"shot":')
        heads.append(json.loads(line[:i] + '}'))
        shots.append(line[i + 8:].rstrip('\n'))
        if len(shots) >= 40000:
            flush(heads, shots); heads, shots = [], []
if shots:
    flush(heads, shots)
os.remove(out)
# B from our bookkeeping
npl = {l: len(v) for l, v in paulis.items()}
B = sum(rate[l] / npl[l] / pdot * nrej[(l, k)] / nsh[(l, k)] for (l, k) in nsh)
sum_rp = sum(rate[l] / pdot for l in npl)
mixed = sum(1 for f in nsh if 0 < nrej[f] < nsh[f])
np_by_op = defaultdict(set)
for l, v in npl.items():
    np_by_op[opof[l]].add(v)
# fault by fault against the census
cz = np.load('%s/res/%s_%s.faults.npz' % (CEN, name, noise))
cen = {(int(l), int(k)): (int(n), int(s), float(rf)) for l, k, n, s, rf in zip(cz['loc'], cz['k'], cz['nrej'], cz['S'], cz['rf'])}
same_set = set(cen) == set(nsh)
disagree = []
for f in nsh:
    a = nrej[f] / nsh[f]
    n, s, rf = cen[f]
    if abs(a - n / s) > 0:
        disagree.append(dict(loc=f[0], k=f[1], op=opof[f[0]], ours=a, census=n / s, w=rf / pdot))
    assert abs(rf - rate[f[0]] / npl[f[0]]) < 1e-15
res = dict(name=name, noise=noise, seed=seed, samples=samples, engine=agg, status=st_count, n_locations=len(npl),
           n_faults=len(nsh), B=B, sum_rate_over_p=sum_rp, faults_mixed=mixed,
           n_paulis_by_op={k: sorted(v) for k, v in np_by_op.items()}, same_fault_set_as_census=same_set,
           rf_matches_census=True, n_disagree_with_census=len(disagree),
           B_weight_disagree=sum(abs(d['ours'] - d['census']) * d['w'] for d in disagree), disagree=disagree[:100],
           seconds=time.time() - t0, engine_seconds=te)
json.dump(res, open('%s/rerun_single_%s_%s.json' % (R, name, noise), 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k not in ('disagree', 'engine')}, indent=1))
