"""Check 2: class 1 (catalyst X_L from three faults) for o7c33 SD6, our own enumeration and importance sample.

    python3 xl.py <design> <c0> <c1> <nsample> <per> <seed> [enum_only]

1. Every single fault (location x Pauli of its channel) on catalyst qutrits and CC gates is pushed forward through
   the qutrit Clifford ops (TSUM, TSUMI, resets, measurements) by our own frame code until each affected data qutrit
   meets its next CC (its contact) or the final readout. Candidates: faults whose data effect is X-type only
   (some x != 0, every data z = 0), with every contact tick in [c0, c1]. Qubit parts (HDEP2) and ancilla parts are
   kept and left to the engine.
2. Triples of candidates whose summed data effect is an X logical (H_Z a = 0, a.z_L != 0), grouped by effect
   vectors; total rate W = sum over triples of the product of the fault rates.
3. nsample triples drawn with probability proportional to the rate product, each run `per` times (forcemulti on the
   zero-rate circuit), decoded with the production decoder. A = W/p^3 * mean(acceptance-and-failure), overall and at
   score >= 85 dB, with a standard error over the sampled triples.
"""
import collections
import glob
import itertools
import json
import math
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from vpir import Pir, channel_paulis  # noqa: E402

design, c0, c1, nsample, per, seed = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), \
    int(sys.argv[5]), int(sys.argv[6])
enum_only = len(sys.argv) > 7
import vrun  # noqa: E402

src = vrun.pir_path(design)
P = Pir(src)
code = json.load(open(src[:-4] + '.catalyst.json'))[0]
n2 = code['n']
HZ = np.array(code['HZ']) % 3
zL = np.array(code['zL']) % 3
cat = P.cat_data
pos = {q: j for j, q in enumerate(cat)}
pval = 1e-3

# CC contacts: per data qutrit the list of (tick, fline, gate, layer)
cc_list = collections.defaultdict(list)
w = 0
for (t, op, a, fl) in P.ops:
    if op == 'CC':
        for j in range(0, len(a), 3):
            cc_list[int(a[j + 2])].append((t, fl, int(a[j])))
            w = max(w, int(a[j]) + 1)
for q in cc_list:
    cc_list[q] = [(t, fl, k // w, r) for k, (t, fl, r) in enumerate(cc_list[q])]
final_tick = max(t for (t, op, a, fl) in P.ops if op == 'TMX')
fold = {}
for q in cc_list:
    for (t, fl, g, r) in cc_list[q]:
        if (g, r) not in fold or fl < fold[(g, r)][1]:
            fold[(g, r)] = (t, fl)

QOPS = ('TSUM', 'TSUMI', 'TR', 'TRX', 'TM', 'TMX', 'CC', 'TC', 'TF', 'TFI', 'TCZ', 'TCZI')
seq = [(fl, t, op, a) for (t, op, a, fl) in P.ops if op in QOPS]
for (fl, t, op, a) in seq:
    assert op not in ('TC', 'TF', 'TFI', 'TCZ', 'TCZI'), op


def effect(L, pauli):
    """Data effect of one fault: dict pos -> (x, z, contact tick, gate, layer); None if a qutrit frame meets an op
    we do not model."""
    fr = {}
    if L['op'] in ('TDEP1', 'TXERR', 'TZERR'):
        if pauli != (0, 0):
            fr[L['q'][0]] = [pauli[0], pauli[1]]
    elif L['op'] == 'TDEP2':
        for k, qq in enumerate(L['q']):
            x, z = pauli[2 * k], pauli[2 * k + 1]
            if x or z:
                fr[qq] = [x, z]
    elif L['op'] == 'HDEP2':
        x, z = pauli[2], pauli[3]
        if x or z:
            fr[L['q'][1]] = [x, z]
    out = {}
    for (fl, t, op, a) in seq:
        if not fr:
            break
        if fl <= L['fline']:
            continue
        if op in ('TSUM', 'TSUMI'):
            s = 1 if op == 'TSUM' else -1
            for j in range(0, len(a), 2):
                c, tg = int(a[j]), int(a[j + 1])
                if c in fr or tg in fr:
                    fc = fr.setdefault(c, [0, 0])
                    ft = fr.setdefault(tg, [0, 0])
                    ft[0] = (ft[0] + s * fc[0]) % 3
                    fc[1] = (fc[1] - s * ft[1]) % 3
                    for qq in (c, tg):
                        if fr[qq] == [0, 0]:
                            del fr[qq]
        elif op in ('TR', 'TRX'):
            for qq in a:
                fr.pop(int(qq), None)
        elif op in ('TM', 'TMX'):
            for qq in a:
                qq = int(qq)
                if qq in fr:
                    f = fr.pop(qq)
                    if qq in pos:          # final readout of the data
                        out[pos[qq]] = (f[0], f[1], t, 2, 0)
        elif op == 'CC':
            for j in range(0, len(a), 3):
                tg = int(a[j + 2])
                if tg in fr:
                    f = fr.pop(tg)
                    g = [c for c in cc_list[tg] if c[1] == fl][0]
                    out[pos[tg]] = (f[0], f[1], t, g[2], g[3])
    for qq, f in fr.items():
        if qq in pos:
            out[pos[qq]] = (f[0], f[1], final_tick, 2, 0)
    return out


npauli = {}
cands = []
for L in P.locs:
    if L['kind'] == 'q':
        continue
    ch = channel_paulis(L['op'])
    for pa in ch:
        e = effect(L, pa)
        if not e:
            continue
        if any(v[1] for v in e.values()):
            continue
        vec = tuple(sorted((j, v[0]) for j, v in e.items() if v[0]))
        if not vec:
            continue
        ticks = [v[2] for v in e.values()]
        if min(ticks) < c0 or max(ticks) > c1:
            continue
        c2 = []
        for v in e.values():
            if v[3] == 2 and v[2] == final_tick:
                c2.append(v[2])
                continue
            ft_, ffl = fold[(v[3], v[4])]
            c2.append(ft_ if L['fline'] < ffl else v[2])
        cands.append(dict(loc=L['loc'], pauli=pa, contact2=min(c2), rate=L['rate'] / len(ch), vec=vec, op=L['op'], tick=L['tick'],
                          contact=tuple(sorted(set((v[2], v[3], v[4]) for v in e.values())))))
print('candidates', len(cands))
byvec = collections.defaultdict(list)
for c in cands:
    byvec[c['vec']].append(c)
vecs = sorted(byvec)
print('distinct effect vectors', len(vecs), 'weights', collections.Counter(len(v) for v in vecs))
for v in vecs:
    if len(v) > 1:
        print('  multi-qutrit effect', v, 'rate/p', sum(c['rate'] for c in byvec[v]) / pval,
              sorted(set((c['op'], c['tick']) for c in byvec[v]))[:6])


def arr(v):
    a = np.zeros(n2, dtype=np.int64)
    for j, x in v:
        a[j] = (a[j] + x) % 3
    return a


def is_logical(a):
    return not (HZ.dot(a) % 3).any() and int(a.dot(zL) % 3) != 0


# weight-3 X logical representatives (exhaustive)
reps = []
for supp in itertools.combinations(range(n2), 3):
    for ex in itertools.product((1, 2), repeat=3):
        a = np.zeros(n2, dtype=np.int64)
        a[list(supp)] = ex
        if is_logical(a):
            reps.append((supp, ex))
print('weight-3 X logicals (support, exponents):', len(reps), reps)
# pairs of effect vectors that already sum to a logical (would make t = 2)
pairs2 = [(u, v) for u, v in itertools.combinations_with_replacement(vecs, 2)
          if is_logical(arr(u) + arr(v)) or is_logical(arr(u) + 2 * arr(v))]
print('effect-vector pairs summing to an X logical:', len(pairs2), pairs2[:10])

# vector triples
W = collections.OrderedDict()
Va = {v: arr(v) for v in vecs}
Wv = {v: sum(c['rate'] for c in byvec[v]) for v in vecs}
W2v = {v: sum(c['rate'] ** 2 for c in byvec[v]) for v in vecs}
W3v = {v: sum(c['rate'] ** 3 for c in byvec[v]) for v in vecs}
for i, u in enumerate(vecs):
    for j in range(i, len(vecs)):
        v = vecs[j]
        for k in range(j, len(vecs)):
            x = vecs[k]
            ok = False
            for sv in (1, 2):
                for sx in (1, 2):
                    if is_logical(Va[u] + sv * Va[v] + sx * Va[x]):
                        ok = True
            if not ok:
                continue
            if u == v == x:
                wgt = (Wv[u] ** 3 - 3 * Wv[u] * W2v[u] + 2 * W3v[u]) / 6
            elif u == v:
                wgt = (Wv[u] ** 2 - W2v[u]) / 2 * Wv[x]
            elif v == x:
                wgt = (Wv[v] ** 2 - W2v[v]) / 2 * Wv[u]
            else:
                wgt = Wv[u] * Wv[v] * Wv[x]
            if wgt > 0:
                W[(u, v, x)] = wgt
Wtot = sum(W.values())
print('vector triples', len(W), 'total rate W/p^3 = %.2f' % (Wtot / pval ** 3))
wt = collections.Counter()
for k, v in W.items():
    wt[tuple(len(x) for x in k)] += v / pval ** 3
print('W/p^3 by effect weights', dict(wt))
if enum_only:
    sys.exit(0)

# importance sample
rng = np.random.default_rng(seed)
keys = list(W)
pk = np.array([W[k] for k in keys]) / Wtot


def draw(lst, m):
    r = np.array([c['rate'] for c in lst])
    r = r / r.sum()
    while True:
        idx = rng.choice(len(lst), size=m, p=r)
        if len(set(idx)) == m:
            return [lst[i] for i in idx]


samples = []
for s in range(nsample):
    k = keys[rng.choice(len(keys), p=pk)]
    cnt = collections.Counter(k)
    fl = []
    for v, m in cnt.items():
        fl += draw(byvec[v], m)
    samples.append(fl)
valid = np.array([len(set(c['loc'] for c in fl)) == 3 for fl in samples])
same_sign = np.array([is_logical(sum(arr(c['vec']) for c in fl)) for fl in samples])
print('sampled triples with a repeated location (counted as 0):', int((~valid).sum()))
lists = [['@%d %s' % (c['loc'], ' '.join(str(x) for x in c['pauli'])) for c in fl] for fl in samples]
tag = 'xl_%s_%d_%d_s%d' % (design, c0, c1, seed)
shots = vrun.run_multi(src, lists, per, seed, tag)
fit = sorted(glob.glob('%s/studies/LADDER/out/%s_SD6_0.001/*.jsonl.gz' % (vrun.BASE, design)))[0]
D = vrun.Dec(src, vrun.QPRIOR['SD6'], fit, '%s/runs/f1_%s.json' % (vrun.VER, design))
r = D.decode(shots)
lid = r['s'] // per
fail = r['ok'] & (1 - r['F'] > 1e-6)
paf = np.bincount(lid, weights=fail, minlength=nsample) / per * valid
paf85 = np.bincount(lid, weights=fail & (r['g'] >= 85), minlength=nsample) / per * valid
pinf = np.bincount(lid, weights=np.where(fail, 1 - r['F'], 0), minlength=nsample) / per * valid
pacc = np.bincount(lid, weights=r['ok'], minlength=nsample) / per * valid


def est(x):
    return Wtot / pval ** 3 * x.mean(), Wtot / pval ** 3 * x.std(ddof=1) / math.sqrt(len(x))


def spread(fl):
    t = [c['contact2'] for c in fl]
    return max(t) - min(t)


res = dict(design=design, c0=c0, c1=c1, nsample=nsample, per=per, seed=seed, W_over_p3=Wtot / pval ** 3,
           n_candidates=len(cands), reps=reps, pairs_summing_to_logical=[list(map(list, x)) for x in pairs2])
res['A_all'] = est(paf)
res['A_85'] = est(paf85)
res['A_infid'] = est(pinf)
res['A_acc'] = est(pacc)
sp = np.array([spread(fl) for fl in samples])
ilo, ihi = [int(x) for x in os.environ.get('INNER', '25,53').split(',')]
inner = np.array([all(ilo <= cc[0] <= ihi for c in fl for cc in c['contact']) for fl in samples])
for lab, m in (('inner', inner), ('outer', ~inner), ('inner_spread<=12', inner & (sp <= 12)),
               ('spread<=12', sp <= 12), ('spread>12', sp > 12), ('samesign', same_sign),
               ('flipsign', ~same_sign), ('samesign_spread<=12', same_sign & (sp <= 12))):
    res['A_all_' + lab] = est(paf * m)
    res['A_85_' + lab] = est(paf85 * m)
# by contact pattern (gate, layer) of the three faults
pat = collections.defaultdict(lambda: np.zeros(nsample))
pat85 = collections.defaultdict(lambda: np.zeros(nsample))
for s, fl in enumerate(samples):
    key = str(sorted((c['contact'][0][1], c['contact'][0][2]) for c in fl))
    pat[key][s] = paf[s]
    pat85[key][s] = paf85[s]
res['by_pattern'] = {k: dict(W_share=float(np.mean([1 if str(sorted((c['contact'][0][1], c['contact'][0][2])
                                                                   for c in fl)) == k else 0 for fl in samples])),
                             A_all=est(pat[k]), A_85=est(pat85[k])) for k in pat}
Fv = collections.Counter(np.round(r['F'][fail], 3))
res['F_hist_failures'] = {str(k): int(v) for k, v in Fv.items()}
g = r['g'][fail]
res['g_hist_failures'] = np.histogram(g, bins=[0, 15, 30, 45, 60, 75, 85, 200])[0].tolist()
res['samples'] = [dict(faults=lists[s], paf=float(paf[s]), paf85=float(paf85[s]),
                       contacts=[c['contact'] for c in samples[s]], contact2=[c['contact2'] for c in samples[s]],
                       ops=[(c['op'], c['tick']) for c in samples[s]], valid=bool(valid[s]), same_sign=bool(same_sign[s]))
                  for s in range(nsample)]
json.dump(res, open('%s/runs/%s.json' % (vrun.VER, tag), 'w'), indent=1)
for k in ('A_all_inner', 'A_85_inner', 'A_all_outer', 'A_85_outer', 'A_all_inner_spread<=12', 'A_85_inner_spread<=12',
          'W_over_p3', 'A_all', 'A_85', 'A_infid', 'A_acc', 'A_all_spread<=12', 'A_85_spread<=12', 'A_all_spread>12',
          'A_85_spread>12', 'A_all_samesign', 'A_85_samesign', 'A_all_flipsign', 'A_85_flipsign',
          'A_all_samesign_spread<=12', 'A_85_samesign_spread<=12', 'F_hist_failures', 'g_hist_failures'):
    print(k, res[k])
for k, v in sorted(res['by_pattern'].items(), key=lambda kv: -kv[1]['A_all'][0]):
    print('pattern', k, 'share %.3f' % v['W_share'], 'A_all %.2f +- %.2f' % tuple(v['A_all']),
          'A_85 %.2f +- %.2f' % tuple(v['A_85']))
