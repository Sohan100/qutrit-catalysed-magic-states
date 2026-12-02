"""LADDER exact: rule A (algebraic residual) on the engine candidate pairs of cands3.

Rule A. Let f and g touch Q only through catalyst Paulis or full-layer control flips (no partial C-hat), with the
real-time decoders acting as for each fault alone. Each such fault has a data error D = (a, b) at its first Q contact
(its first fold, or its pending CC-target Pauli). After both contacts the catalyst carries E = +-(D_f + s D_g), with
s = +-1 fixed in a path (layer sign flips act on both alike after both exist). E stays until the end (no further
faults, no catalyst correction after preparation). If for both s the residual has a nonzero X-check syndrome (its Z
part is then still there at the final TMX readout, so the final syndrome is nonzero), or has a nonzero syndrome on some
check with at least two measurement slots after the later contact, the pair is rejected in every path.

    python3 cands4.py <pir> <c3.cands3.json> <out stem> <jsonl> [<jsonl> ...]
"""
import collections, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pircat import PirCat  # noqa: E402
from rtdec import RtDecoders  # noqa: E402

pir, c3p, stem = sys.argv[1:4]
shots = sys.argv[4:]
t0 = time.time()
P = PirCat(pir)
C3 = json.load(open(c3p))
qtype = C3['qtype']
pairs = C3['pairs']
print('pairs in', len(pairs), flush=True)
# check coefficients: (type, support) -> {pos: coef}
coef = {}
pend = None
cat = None
for line in open(pir):
    f = line.split()
    if not f:
        continue
    if f[0] == 'CATALYST':
        cat = [int(x) for x in f[4:] if not x.startswith('init')]
    if f[0] == 'QLINK_CAT':
        cf = {int(x.split(':')[0]): int(x.split(':')[1]) for x in f[3:]}
        coef[(f[2], tuple(sorted(cf)))] = cf
n = len(cat)
# series -> (type, coef dict, sorted det ticks)
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from post.softcat import CatalystSeries  # noqa: E402
cs = CatalystSeries(pir)
SER = []
for key, ds in cs.series.items():
    if len(ds) < 2:
        continue
    typ, supp = key[0], tuple(sorted(key[1]))
    SER.append((typ, coef[(typ, supp)], sorted(P.det_tick[d] for d in ds)))
proto = json.load(open(pir[:-4] + '.protocol.json'))
HX = proto['cat_final']['HX']
# first Q contact data error of every fault, and its record flips (for the decoder linearity test)
D = {}
RF = {}
RD = RtDecoders(pir)
for path in shots:
    for line in open(path):
        d = json.loads(line)
        j = d['j']
        if j in D:
            continue
        rf = d.get('rf', [])
        RF[j] = dict(zip(rf[0::2], rf[1::2]))
        ft = d.get('ft', '').split()
        if not ft:
            D[j] = None
            continue
        evs = [e for e in ft if e[0] in 'FP']
        if not evs:
            D[j] = (-1, (0,) * n, (0,) * n)       # no catalyst Pauli (full-layer control flips only)
            continue
        t0e = min(int(e[1:].split(':')[0]) for e in evs)
        a = [0] * n
        b = [0] * n
        for e in evs:
            parts = e[1:].split(':')
            if int(parts[0]) != t0e:
                continue
            if e[0] == 'F':
                for i in range(n):
                    a[i] = (a[i] + int(parts[1][i])) % 3
                    b[i] = (b[i] + int(parts[2][i])) % 3
            else:
                pos = int(parts[1])
                a[pos] = (a[pos] + int(parts[2][0])) % 3
                b[pos] = (b[pos] + int(parts[2][1])) % 3
        D[j] = (t0e, tuple(a), tuple(b))
print('data errors loaded %.0fs' % (time.time() - t0), flush=True)


def rejected(Df, Dg):
    tq = max(Df[0], Dg[0])
    for s in (1, 2):
        a = [(x + s * y) % 3 for x, y in zip(Df[1], Dg[1])]
        b = [(x + s * y) % 3 for x, y in zip(Df[2], Dg[2])]
        if any(sum(h[i] * b[i] for i in range(n)) % 3 for h in HX):
            continue                      # Z part reaches the final readout: nonzero final syndrome
        ok = False
        for typ, cf, ticks in SER:
            v = a if typ == 'Z' else b
            if sum(c * v[i] for i, c in cf.items()) % 3 and sum(1 for t in ticks if t > tq) >= 2:
                ok = True
                break
        if not ok:
            return False                  # this sign may be accepted
    return True


keep = []
cnt = collections.Counter()
for j1, j2 in pairs:
    if qtype[j1] in ('pauli', 'clayer') and qtype[j2] in ('pauli', 'clayer') and D.get(j1) and D.get(j2):
        if RD.nonlinear(RF[j1], RF[j2]):
            cnt['nonlinear decoder (kept)'] += 1
        elif rejected(D[j1], D[j2]):
            cnt['rule A'] += 1
            continue
    keep.append((j1, j2))
cnt['engine pairs'] = len(keep)
print(dict(cnt), '%.0fs' % (time.time() - t0), flush=True)
json.dump(dict(summary=dict(cnt), pairs=keep), open(stem + '.cands4.json', 'w'))
