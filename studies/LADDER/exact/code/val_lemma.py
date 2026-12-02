"""LADDER exact: check lemma 1/2 (a pair with a Q-free member is a path of the other member plus the Q-free flips)
against the engine on random pairs.

    python3 val_lemma.py <pir> <singles.idx.json> <singles.jsonl> <qt16.jsonl> <npairs> <per> <out json>
For each pair (f, g) with g Q-free and no real-time decoder correcting differently: run f alone and the pair with the
same engine streams (rawseed) and check, seed by seed, that the pair's detector values, final verdict and logical
frame parities equal f's plus g's flips, and that the path probabilities are equal. Reports mismatches.
"""
import collections, json, os, random, subprocess, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pirmap import ARITY2  # noqa: E402
from pircat import PirCat  # noqa: E402
from rtdec import RtDecoders  # noqa: E402

pir, idxp, singp, qtp, npairs, per, outp = sys.argv[1:8]
npairs, per = int(npairs), int(per)
ENG = '@QCAT_ROOT@/studies/LADDER/exact/engine/protosim_x'
idx = json.load(open(idxp))
P = PirCat(pir)
RD = RtDecoders(pir)
rows = collections.defaultdict(list)
for path in (singp, qtp):
    for line in open(path):
        d = json.loads(line)
        rows[d['j']].append(d)
qt = set(j for j, rs in rows.items() if any(r.get('ft') for r in rs))
qf = [j for j in rows if j not in qt]
qtl = sorted(qt)
rnd = random.Random(5)


proto = json.load(open(pir[:-4] + '.protocol.json'))
XL, HX = proto['cat_final']['xL'], proto['cat_final']['HX']
outer = json.load(open(pir[:-4] + '.outer.json'))
ZP = [outer['data_ids'].index(q) for q in outer['zbar']]
XP = [outer['data_ids'].index(q) for q in outer['xbar']]


def finkey(fin):
    if fin is None:
        return None
    m = [int(c) for c in fin]
    return (sum(a * b for a, b in zip(XL, m)) % 3, tuple(sum(a * b for a, b in zip(h, m)) % 3 for h in HX))


def lg(fx, fz):
    return (sum(int(fx[i]) for i in ZP) % 2, sum(int(fz[i]) for i in XP) % 2)


def sig(d):
    """detector values, final-string verdict (lambda, X syndrome), logical frame parities of one shot"""
    return (tuple(sorted(zip(d['det'], d['dv']))), finkey(d.get('fin')), lg(d['fx'], d['fz']))


def add(df, dg, fin_g):
    """signature of shot df of f plus the frame flips of Q-free g (detector values, final flips, frame)"""
    dv = dict(zip(df['det'], df['dv']))
    for d, v in zip(dg['det'], dg['dv']):
        dv[d] = (dv.get(d, 0) + v) % P.det_mod[d]
    dv = tuple(sorted((d, v) for d, v in dv.items() if v))
    fin = None if df.get('fin') is None else ''.join(str((int(a) + b) % 3) for a, b in zip(df['fin'], fin_g))
    fx = ''.join(str(int(a) ^ int(b)) for a, b in zip(df['fx'], dg['fx']))
    fz = ''.join(str(int(a) ^ int(b)) for a, b in zip(df['fz'], dg['fz']))
    return (dv, finkey(fin), lg(fx, fz))


def finflip(d):
    rf = d.get('rf', [])
    fl = dict(zip(rf[0::2], rf[1::2]))
    return [fl.get(r, 0) % 3 for r in P.final_recs]


def fline(j):
    e = idx[j]
    n = 4 if e[6] in ARITY2 else 2
    return '@%d %s' % (e[0], ' '.join(str(x) for x in e[1:1 + n]))


pairs = []
while len(pairs) < npairs:
    f = rnd.choice(qtl) if rnd.random() < 0.7 else rnd.choice(qf)
    g = rnd.choice(qf)
    if f == g or idx[f][0] == idx[g][0]:
        continue
    rf_f = dict(zip(rows[f][0].get('rf', [])[0::2], rows[f][0].get('rf', [])[1::2]))
    rf_g = dict(zip(rows[g][0].get('rf', [])[0::2], rows[g][0].get('rf', [])[1::2]))
    if RD.nonlinear(rf_f, rf_g):
        continue
    pairs.append((f, g))
# same engine streams for f alone and for the pair (rawseed=1: sample k uses stream seed+k in every list)
lp = outp + '.lists'
with open(lp, 'w') as fh:
    fh.write('%\n'.join(fline(f) + '\n' + '%\n' + fline(f) + '\n' + fline(g) + '\n' for f, g in pairs))
op = outp + '.jsonl'
subprocess.check_call([ENG, pir, 'multi', 'lists=' + lp, 'per=%d' % per, 'seed=99', 'rawseed=1', 'out=' + op],
                      stdout=subprocess.DEVNULL)
eng = collections.defaultdict(dict)
for line in open(op):
    d = json.loads(line)
    eng[d['j']][d['k']] = d
bad = []
nshots = 0
for k, (f, g) in enumerate(pairs):
    dg = rows[g][0]
    fg = finflip(dg)
    for s_ in range(per):
        alone, pair = eng[2 * k][s_], eng[2 * k + 1][s_]
        nshots += 1
        if alone['st'] == 'unsupported' or pair['st'] == 'unsupported':
            continue
        if sig(pair) != add(alone, dg, fg) or alone['lp'] != pair['lp']:
            bad.append(dict(f=f, g=g, qt=f in qt, seed=s_, pair=[sig(pair)[0], sig(pair)[1]],
                            pred=[add(alone, dg, fg)[0], add(alone, dg, fg)[1]], lp=[alone['lp'], pair['lp']]))
            break
res = dict(pairs=len(pairs), shots=nshots, mismatching_pairs=len(bad), examples=bad[:10])
json.dump(res, open(outp, 'w'), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != 'examples'}))
os.remove(lp)
os.remove(op)
