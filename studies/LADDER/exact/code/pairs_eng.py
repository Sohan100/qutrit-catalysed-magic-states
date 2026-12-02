"""LADDER exact: run fault pairs (or any fault sets) through the engine and the production acceptance and decoder.

    python3 pairs_eng.py <pir> <q> <f1 json> <singles.idx.json> <cands json (key 'pairs' or 'sets')> <out stem>
                         [per] [chunk] [per2]
First pass: `per` engine seeds per set (abort=1, tl2s early abort). Sets that fail in any seed get a second pass
with `per2` seeds.
Writes <stem>.eng.json with every set accepted in some seed: acceptance and acceptance-and-failure fractions,
outcomes (1-F, score) and the rate product.
"""
import collections, json, os, subprocess, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from dec import Dec  # noqa: E402
from pirmap import ARITY2  # noqa: E402
from pircat import PirCat  # noqa: E402

B = '@QCAT_ROOT@'
ENG = B + '/studies/LADDER/exact/engine/protosim_x'
pir, q, f1, idxp, candp, stem = sys.argv[1:7]
per = int(sys.argv[7]) if len(sys.argv) > 7 else 16
chunk = int(sys.argv[8]) if len(sys.argv) > 8 else 20000
per2 = int(sys.argv[9]) if len(sys.argv) > 9 else 256
idx = json.load(open(idxp))
C = json.load(open(candp))
sets = C.get('sets') or [list(p) for p in C['pairs']]
t0 = time.time()
# SAMPLE=N: importance sample N sets with probability proportional to their rate product (with replacement). Then
# A = (sum of rate products) x (mean acceptance-and-failure fraction of the sample) is unbiased.
NS = int(os.environ.get('SAMPLE', '0'))
SEEDBASE = int(os.environ.get('SEEDBASE', '0'))   # engine seeds SEEDBASE + 2 chunk (+1 second pass)
W_all = None
if os.environ.get('PRESAMPLED') == '1':
    # the sets are already an importance sample with total weight C['W_all'] (xl2_sample.py)
    NS = len(sets)
    W_all = float(C['W_all'])
elif NS:
    rfp = np.array([float(np.prod([idx[j][5] for j in s_])) for s_ in sets])
    W_all = float(rfp.sum())
    rng = np.random.default_rng(int(os.environ.get('SAMPLE_SEED', '1')))
    pick = rng.choice(len(sets), size=NS, replace=True, p=rfp / rfp.sum())
    sets = [sets[i] for i in pick]


def log(*a):
    print('[%.0fs]' % (time.time() - t0), *a, flush=True)


def fline(j):
    e = idx[j]
    n = 4 if e[6] in ARITY2 else 2
    return '@%d %s' % (e[0], ' '.join(str(x) for x in e[1:1 + n]))


D = Dec(pir, float(q), f1)
# tl2s early abort: the engine stops a shot once a catalyst series has fired twice (rejected anyway)
SER = stem + '.series.txt'
with open(SER, 'w') as fh:
    for d, s_ in sorted(PirCat(pir).det_series.items()):
        fh.write('%d %d\n' % (d, s_))


def run(batch, nper, seed):
    lp = stem + '.tmp.lists'
    op = stem + '.tmp.jsonl'
    with open(lp, 'w') as fh:
        fh.write('%\n'.join('\n'.join(fline(j) for j in s) + '\n' for s in batch))
    subprocess.check_call([ENG, pir, 'multi', 'lists=' + lp, 'per=%d' % nper, 'seed=%d' % seed, 'abort=1',
                           'series=' + SER, 'out=' + op], stdout=subprocess.DEVNULL)
    # decode each distinct row once: acceptance and decoding depend only on the fired detectors, the final string
    # verdict, the logical frame parities and psi
    uniq = {}
    owners = collections.defaultdict(list)
    for l in open(op):
        d = json.loads(l)
        if d.get('st') not in ('accepted', 'completed') or 'fin' not in d:
            continue
        a = sum(int(d['fx'][i]) for i in D.A.zbar_pos) % 2
        b = sum(int(d['fz'][i]) for i in D.A.xbar_pos) % 2
        key = (tuple(d['det']), d['lam'], d['fs0'], a, b, tuple(round(x, 9) for x in d['psi']))
        if key not in uniq:
            uniq[key] = d
        owners[key].append(d['j'])
    os.remove(lp)
    os.remove(op)
    keys = list(uniq)
    keep, r = D.run([uniq[k] for k in keys])
    acc = collections.Counter()
    fail = collections.Counter()
    outc = collections.defaultdict(collections.Counter)
    for i, si in enumerate(r['sel']):
        k = keys[si]
        bad = 1 - r['F'][i] > 1e-6
        for jj in owners[k]:
            acc[jj] += 1
            if bad:
                fail[jj] += 1
                outc[jj][(round(float(1 - r['F'][i]), 4), round(float(r['g'][i]), 1))] += 1
    return acc, fail, outc


res = []
nacc_sets = 0
for c0 in range(0, len(sets), chunk):
    batch = sets[c0:c0 + chunk]
    ci = c0 // chunk
    acc, fail, outc = run(batch, per, (SEEDBASE + 2 * ci) if SEEDBASE else 1000 + c0)
    nacc_sets += sum(1 for i in range(len(batch)) if acc[i] > 0)
    # second pass only for sets that failed in some first-pass seed (sets accepted without a failure in `per` seeds
    # are counted in n_accepted_sets)
    hit = [i for i in range(len(batch)) if fail[i] > 0]
    if hit:
        sub = [batch[i] for i in hit]
        acc2, fail2, outc2 = run(sub, per2, (SEEDBASE + 2 * ci + 1) if SEEDBASE else 777 + c0)
        for k, i in enumerate(hit):
            s = batch[i]
            rf = 1.0
            for j in s:
                rf *= idx[j][5]
            res.append(dict(set=s, rf=rf, acc1=acc[i] / per, acc=acc2[k] / per2, accfail=fail2[k] / per2,
                            accfail1=fail[i] / per, per2=per2,
                            outcomes=sorted([[a, g, c / per2] for (a, g), c in outc2[k].items()], key=lambda x: -x[2])))
    log('sets %d/%d, accepted in some seed so far %d, failing %d' % (min(c0 + chunk, len(sets)), len(sets), nacc_sets,
                                                                      sum(1 for x in res if x['accfail'] > 0 or x['accfail1'] > 0)))
out = dict(per=per, per2=per2, n_sets=len(sets), n_accepted_sets=nacc_sets, results=res)
if NS:
    # every sampled set counts once (duplicates too); estimate from the first-pass fraction refined by the second pass
    m = sum(x['accfail'] for x in res) / NS
    m_hi = sum(sum(o[2] for o in x['outcomes'] if o[1] >= 85) for x in res) / NS
    out.update(sampled=NS, W_all=W_all, A_est=W_all * m, A_est_hi85=W_all * m_hi,
               A_est_infid=W_all * sum(sum(o[0] * o[2] for o in x['outcomes']) for x in res) / NS)
    log('sampled', NS, 'of', len(C.get('sets') or C['pairs']), 'W_all', W_all, 'A_est', out['A_est'],
        'A_est(g>=85)', out['A_est_hi85'])
json.dump(out, open(stem + '.eng.json', 'w'))
A = sum(x['rf'] * x['accfail'] for x in res)
log('done. sum rf*accfail =', A)
