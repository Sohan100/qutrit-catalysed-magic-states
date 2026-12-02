"""LADDER exact: every fault pair with at least one Q-free member (and no real-time decoder fed by both), evaluated
exactly from single-fault engine runs.

Why this is exact (EXACT.md, lemma 1 and 2). A Q-free fault never puts a frame on a catalyst qutrit at a fold, never
flips a CC control and never makes a real-time decoder correct. Frames propagate linearly, so in a pair {f, g} with g
Q-free and no decoder fed by both: the engine's Q state, its random choices and every ideal record value are those of f
alone, and the records are f's plus g's frame flips. Detector values add (mod 2 or 3), the final TMX string adds, the
outer frames add, psi_out is f's. So every path of the pair is a path of f with g's flips added, with the same
probability. We take the paths of f from its engine samples (4 for Q-free f, where all samples agree, 16 for f that
touches Q), apply the production tl2s rule and the production decoders (dec.py) to the sums, and record every accepted
failing combination with its rate product and path probability.

    python3 pairs_py.py <pir> <q> <f1 json> <singles.idx.json> <singles.jsonl> <qt16.jsonl> <out stem>
"""
import collections, json, math, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from pircat import PirCat, INF  # noqa: E402
from dec import Dec  # noqa: E402
from post.decoders import fidelity  # noqa: E402
from post.mirror import decode_gap  # noqa: E402
from post.liftgap_t import decode_with_extras, rows_for  # noqa: E402
from rtdec import RtDecoders  # noqa: E402

pir, q, f1, idxp, singp, qtp, stem = sys.argv[1:8]
t0 = time.time()
P = PirCat(pir)
Dc = Dec(pir, float(q), f1)
A = Dc.A
ndet = A.ndet
proto = json.load(open(pir[:-4] + '.protocol.json'))
xL = np.array(proto['cat_final']['xL'])
HX = np.array(proto['cat_final']['HX'])
idx = json.load(open(idxp))
NF = len(idx)
catside = set(d for d in range(ndet) if A.tags[d] & {'CAT', 'PS', 'FLAG'})
zpos, xpos = A.zbar_pos, A.xbar_pos
frec = P.final_recs
rec_dec = P.rec_dec
RD = RtDecoders(pir)
drec = set(r for rs in RD.reads.values() for r in rs)


def log(*a):
    print('[%.0fs]' % (time.time() - t0), *a, flush=True)


def fin_ok(fin):
    m = np.array(fin)
    return int(xL.dot(m) % 3) == 1 and not np.any(HX.dot(m) % 3)


# ---------------------------------------------------------------- load
qt_rows = collections.defaultdict(list)
for line in open(qtp):
    d = json.loads(line)
    qt_rows[d['j']].append(d)
qt = set(qt_rows)
qf_rows = collections.defaultdict(list)
for line in open(singp):
    d = json.loads(line)
    if d['j'] in qt or d.get('ft'):
        qt.add(d['j'])
        continue
    qf_rows[d['j']].append(d)
log('QF faults', len(qf_rows), 'QT faults', len(qt), 'QT rows', sum(len(v) for v in qt_rows.values()))
missing = [j for j in qt if j not in qt_rows]
assert not missing, 'QT faults without 16-sample rows: %d' % len(missing)


def decs_of(rf):
    s = set()
    for r in rf[0::2]:
        s |= rec_dec.get(r, set())
    return frozenset(s)


def bits(s):
    return np.frombuffer(s.encode(), dtype=np.uint8) - 48


# noiseless reference: m0 (ideal final string) and psi0 from a Q-free row
m0 = psi0 = None
nondet = 0
QF = {}
for j, rows in qf_rows.items():
    r0 = rows[0]
    rf = r0.get('rf', [])
    fl = dict(zip(rf[0::2], rf[1::2]))
    dfin = tuple(fl.get(r, 0) % 3 for r in frec)
    for r in rows[1:]:
        if r['det'] != r0['det'] or r['dv'] != r0['dv'] or r['fx'] != r0['fx'] or r['fz'] != r0['fz']:
            nondet += 1
            break
    if m0 is None:
        m0 = tuple((int(c) - v) % 3 for c, v in zip(r0['fin'], dfin))
        psi0 = r0['psi']
    fx, fz = bits(r0['fx']), bits(r0['fz'])
    cat = tuple(sorted((d, v) for d, v in zip(r0['det'], r0['dv']) if d in catside))
    outer = tuple(sorted(d for d in r0['det'] if d not in catside))
    QF[j] = dict(cat=cat, outer=outer, dfin=dfin, a=int(fx[zpos].sum() % 2), b=int(fz[xpos].sum() % 2),
                 decs=decs_of(rf), loc=idx[j][0], rf=idx[j][5],
                 dfl=tuple(sorted((r, v) for r, v in zip(rf[0::2], rf[1::2]) if r in drec)))
log('Q-free faults whose samples differ (must be 0):', nondet, ' m0', m0, 'lambda(m0) ok', fin_ok(m0))
psi0c = np.array([psi0[0] + 1j * psi0[1], psi0[2] + 1j * psi0[3]])
QTR = []          # QT rows as path objects
for j, rows in qt_rows.items():
    w = 1.0 / len(rows)
    dj = None
    for r in rows:
        rf = r.get('rf', [])
        if dj is None:
            dj = decs_of(rf)
        fx, fz = bits(r['fx']), bits(r['fz'])
        cat = tuple(sorted((d, v) for d, v in zip(r['det'], r['dv']) if d in catside))
        outer = tuple(sorted(d for d in r['det'] if d not in catside))
        psi = np.array([r['psi'][0] + 1j * r['psi'][1], r['psi'][2] + 1j * r['psi'][3]]) if 'psi' in r else None
        QTR.append(dict(j=j, cat=cat, outer=outer, fin=tuple(int(c) for c in r['fin']) if 'fin' in r else None,
                        a=int(fx[zpos].sum() % 2), b=int(fz[xpos].sum() % 2), psi=psi, decs=dj, loc=idx[j][0],
                        rf=idx[j][5], w=w, st=r['st'],
                        dfl=tuple(sorted((rr, v) for rr, v in zip(rf[0::2], rf[1::2]) if rr in drec))))
log('QT path rows', len(QTR))

# ---------------------------------------------------------------- groups
def group(objs, keyf):
    G = collections.OrderedDict()
    for o in objs:
        k = keyf(o)
        g = G.get(k)
        if g is None:
            g = G[k] = dict(rep=o, W=0.0, locw=collections.defaultdict(float), members=[])
        wt = o['rf'] * o.get('w', 1.0)
        g['W'] += wt
        g['locw'][o['loc']] += wt
        if len(g['members']) < 50:
            g['members'].append(o.get('j', None) if 'j' in o else o['jj'])
    return list(G.values())


for j, o in QF.items():
    o['jj'] = j
qf_groups = group(QF.values(), lambda o: (o['cat'], o['outer'], o['dfin'], o['a'], o['b'], o['decs'], o['dfl']))
for o in QTR:
    o['jj'] = o['j']


def psi_key(p):
    return None if p is None else (round(p[0].real, 9), round(p[0].imag, 9), round(p[1].real, 9), round(p[1].imag, 9))


qt_groups = group(QTR, lambda o: (o['cat'], o['outer'], o['fin'], o['a'], o['b'], psi_key(o['psi']), o['decs'], o['st'],
                                  o['dfl']))
log('QF groups', len(qf_groups), 'QT groups', len(qt_groups))

# ---------------------------------------------------------------- per object: syndromes, acceptance
def drow(cat, outer):
    D = np.zeros(ndet, dtype=np.uint8)
    for d, v in cat:
        D[d] = 1
    for d in outer:
        D[d] = 1
    return D


def syn_sets(D):
    sX = Dc.mX.syndromes(D[None, :])[0]
    sZ = Dc.mZ.syndromes(D[None, :])[0]
    return frozenset(np.flatnonzero(sX).tolist()), frozenset(np.flatnonzero(sZ).tolist())


def outer_syn(outer):
    return syn_sets(drow((), outer))


def accepted(catd, fin):
    fired = [d for d, v in catd.items() if v % P.det_mod[d]]
    return P.reject_tick(fired, fin_ok(fin)) >= INF


for G in qf_groups:
    o = G['rep']
    G['sX'], G['sZ'] = outer_syn(o['outer'])
    G['catd'] = dict(o['cat'])
    G['fin'] = tuple((a + b) % 3 for a, b in zip(m0, o['dfin']))
    G['acc'] = accepted(G['catd'], G['fin'])
    G['pure'] = (not o['cat']) and not any(o['dfin'])
    G['psi'] = psi0c
for G in qt_groups:
    o = G['rep']
    G['sX'], G['sZ'] = outer_syn(o['outer'])
    G['catd'] = dict(o['cat'])
    G['fin'] = o['fin']
    G['acc'] = o['fin'] is not None and o['st'] != 'unsupported' and accepted(G['catd'], G['fin'])
    G['psi'] = o['psi']
log('QF groups pure-outer', sum(G['pure'] for G in qf_groups), 'QF groups accepted', sum(G['acc'] for G in qf_groups),
    'QT groups accepted', sum(G['acc'] for G in qt_groups))

# ---------------------------------------------------------------- decoders on keys
cache_X, cache_Z = {}, {}
TE = Dc.TE
cat_list = TE.cat_dets


def pattern_of(catd):
    return frozenset(TE.det_ks[d] for d, v in catd.items() if v % P.det_mod[d] and d in TE.det_ks)


def decode_keys():
    """decode every pending key in cache_X / cache_Z whose value is None"""
    kx = [k for k, v in cache_X.items() if v is None]
    if kx:
        nX = Dc.mX.circuit.num_detectors
        S = np.zeros((len(kx), nX), dtype=np.uint8)
        for i, k in enumerate(kx):
            S[i, list(k)] = 1
        if Dc.mX.flag_cols:
            S[:, Dc.mX.flag_cols] = 0
        p, g = Dc.lgX.decode(S)
        for i, k in enumerate(kx):
            cache_X[k] = (int(p[i]), float(g[i]))
    kz = [k for k, v in cache_Z.items() if v is None]
    if kz:
        nZ = Dc.mZ.circuit.num_detectors
        S = np.zeros((len(kz), nZ), dtype=np.uint8)
        for i, k in enumerate(kz):
            S[i, list(k[0])] = 1
        Sa = S.copy()
        if Dc.mZ.flag_cols:
            Sa[:, Dc.mZ.flag_cols] = 0
        pZA, _ = decode_gap(Dc.mZ, Sa)
        pZ0, _ = Dc.lgZ.decode(S)
        exs = []
        for k in kz:
            exs.append(TE.extras(None, pat=k[1]) if k[1] else [])
        pZ, gZ, _ = decode_with_extras(Dc.lgZ, rows_for(Dc.lgZ, S), exs)
        for i, k in enumerate(kz):
            cache_Z[k] = (int(pZA[i] ^ pZ0[i] ^ pZ[i]), float(gZ[i]))


FAILS = []          # failing combinations


def nonlin(G1, G2):
    """the pair feeds a real-time decoder that corrects differently than for each fault alone: engine set"""
    if not (G1['rep']['decs'] & G2['rep']['decs']):
        return False
    return RD.nonlinear(dict(G1['rep']['dfl']), dict(G2['rep']['dfl']))


NACC = collections.Counter()


def eval_combo(G1, G2, catd, fin, sX, sZ, a, b, psi, tag):
    """accepted combination: queue keys, evaluate later"""
    pat = pattern_of(catd)
    kx, kz = sX, (sZ, pat)
    if kx not in cache_X:
        cache_X[kx] = None
    if kz not in cache_Z:
        cache_Z[kz] = None
    PEND.append((G1, G2, kx, kz, a, b, psi, tag))
    NACC[tag] += 1


def flush():
    decode_keys()
    for (G1, G2, kx, kz, a, b, psi, tag) in PEND:
        pX, gX = cache_X[kx]
        pZ, gZ = cache_Z[kz]
        aa, bb = a ^ pX, b ^ pZ
        fk = (id(G1), aa, bb)
        F = FCACHE.get(fk)
        if F is None:
            F = FCACHE[fk] = float(fidelity(psi[None, :], np.array([aa]), np.array([bb]))[0])
        if 1 - F > 1e-6:
            W = G1['W'] * G2['W'] - sum(w * G2['locw'].get(l, 0.0) for l, w in G1['locw'].items())
            if W <= 0:
                continue
            FAILS.append(dict(tag=tag, F=F, gX=gX, gZ=gZ, g=min(gX, gZ), W=W, m1=G1['members'][:5], m2=G2['members'][:5]))
    PEND.clear()


PEND = []
FCACHE = {}


def combine(G1, G2, tag):
    if nonlin(G1, G2):
        return                          # a real-time decoder corrects differently: engine set
    catd = dict(G1['catd'])
    for d, v in G2['catd'].items():
        catd[d] = (catd.get(d, 0) + v) % P.det_mod[d]
    if G2 is not None and 'dfin' in G2['rep'] and G2['rep'].get('dfin') is not None and 'fin' in G1:
        fin = tuple((x + y) % 3 for x, y in zip(G1['fin'], G2['rep']['dfin']))
    else:
        fin = G1['fin']
    if not accepted(catd, fin):
        return
    eval_combo(G1, G2, catd, fin, G1['sX'] ^ G2['sX'], G1['sZ'] ^ G2['sZ'], G1['rep']['a'] ^ G2['rep']['a'],
               G1['rep']['b'] ^ G2['rep']['b'], G1['psi'], tag)
    if len(PEND) >= 200000:
        flush()


# inverted index of QF groups by (det, value) of their catalyst-side flips, and the groups with final flips
inv = collections.defaultdict(list)
finflip = []
for i, G in enumerate(qf_groups):
    for d, v in G['catd'].items():
        inv[(d, v)].append(i)
    if any(G['rep']['dfin']):
        finflip.append(i)
catG = [i for i, G in enumerate(qf_groups) if not G['pure']]
pureG = [i for i, G in enumerate(qf_groups) if G['pure']]
log('QF catalyst-side groups', len(catG), 'pure-outer groups', len(pureG))


def rescuers(G):
    """QF groups that can turn the rejected object G into an accepted one. A single Q-free fault adds its flips, so it
    must remove every rejection reason of G: in each catalyst series with two or more fired slots it must cancel at
    least one fired slot, it must cancel every fired PS detector, and it must flip the final string if that is bad."""
    fired = {d: v for d, v in G['catd'].items() if v % P.det_mod[d]}
    per = collections.defaultdict(list)
    for d in fired:
        s_ = P.det_series.get(d)
        if s_ is not None:
            per[s_].append(d)
    sets = []
    for s_, ds in per.items():
        if len(ds) >= 2:
            u = set()
            for d in ds:
                u.update(inv.get((d, (-fired[d]) % P.det_mod[d]), ()))
            sets.append(u)
    for d in fired:
        if d in P.ps_dets:
            sets.append(set(inv.get((d, (-fired[d]) % P.det_mod[d]), ())))
    if G['fin'] is not None and not fin_ok(G['fin']):
        sets.append(set(finflip))
    if not sets:
        return set(range(len(qf_groups)))
    out = sets[0]
    for u in sets[1:]:
        out = out & u
    return out


# 1. Q-free x Q-free
for ii, i in enumerate(catG):
    G1 = qf_groups[i]
    if G1['acc']:
        partners = [k for k in catG if k > i] + pureG
    else:
        partners = [k for k in rescuers(G1) if k != i and (k > i or qf_groups[k]['pure'])]
    for k in partners:
        combine(G1, qf_groups[k], 'QFcat x QF')
flush()
log('QF-cat x QF done: accepted combos', dict(NACC), 'fails', len(FAILS))
# pure x pure: always accepted, X and Z sectors separately (psi ideal: fails iff a wrong or b wrong)
ux = collections.defaultdict(list)
uz = collections.defaultdict(list)
for i in pureG:
    G = qf_groups[i]
    ux[(G['sX'], G['rep']['a'])].append(i)
    uz[(G['sZ'], G['rep']['b'])].append(i)
log('pure-outer distinct X keys', len(ux), 'Z keys', len(uz))
UX = list(ux)
UZ = list(uz)
for i1 in range(len(UX)):
    for i2 in range(i1 + 1, len(UX)):
        k = UX[i1][0] ^ UX[i2][0]
        if k not in cache_X:
            cache_X[k] = None
for i1 in range(len(UZ)):
    for i2 in range(i1 + 1, len(UZ)):
        k = (UZ[i1][0] ^ UZ[i2][0], frozenset())
        if k not in cache_Z:
            cache_Z[k] = None
log('pure x pure keys to decode X', sum(v is None for v in cache_X.values()), 'Z', sum(v is None for v in cache_Z.values()))
decode_keys()
nbadX = nbadZ = 0
for i1 in range(len(UX)):
    for i2 in range(i1 + 1, len(UX)):
        (s1, a1), (s2, a2) = UX[i1], UX[i2]
        if cache_X[s1 ^ s2][0] != a1 ^ a2:
            nbadX += 1
            for g1 in ux[UX[i1]]:
                for g2 in ux[UX[i2]]:
                    G1, G2 = qf_groups[g1], qf_groups[g2]
                    if nonlin(G1, G2):
                        continue
                    W = G1['W'] * G2['W'] - sum(w * G2['locw'].get(l, 0.0) for l, w in G1['locw'].items())
                    FAILS.append(dict(tag='pure x pure X', F=None, gX=cache_X[s1 ^ s2][1], W=W, m1=G1['members'][:5],
                                      m2=G2['members'][:5]))
for i1 in range(len(UZ)):
    for i2 in range(i1 + 1, len(UZ)):
        (s1, b1), (s2, b2) = UZ[i1], UZ[i2]
        if cache_Z[(s1 ^ s2, frozenset())][0] != b1 ^ b2:
            nbadZ += 1
            for g1 in uz[UZ[i1]]:
                for g2 in uz[UZ[i2]]:
                    G1, G2 = qf_groups[g1], qf_groups[g2]
                    if nonlin(G1, G2):
                        continue
                    W = G1['W'] * G2['W'] - sum(w * G2['locw'].get(l, 0.0) for l, w in G1['locw'].items())
                    FAILS.append(dict(tag='pure x pure Z', F=None, gZ=cache_Z[(s1 ^ s2, frozenset())][1], W=W,
                                      m1=G1['members'][:5], m2=G2['members'][:5]))
log('pure x pure: failing X key pairs', nbadX, 'Z key pairs', nbadZ)
# 2a. accepted QT path x pure-outer Q-free: acceptance is the QT path's; the pair fails iff a decoder decision changes
#     (the QT path alone is accepted with F = 1, so psi is the ideal state up to the Pauli the decoders remove)
accQT = [G for G in qt_groups if G['acc']]
for G in accQT:
    kx = G['sX']
    kz = (G['sZ'], pattern_of(G['catd']))
    G['kx'], G['kz'] = kx, kz
    if kx not in cache_X:
        cache_X[kx] = None
    if kz not in cache_Z:
        cache_Z[kz] = None
decode_keys()
nbadself = 0
for G in accQT:
    pX, gX = cache_X[G['kx']]
    pZ, gZ = cache_Z[G['kz']]
    F = float(fidelity(G['psi'][None, :], np.array([G['rep']['a'] ^ pX]), np.array([G['rep']['b'] ^ pZ]))[0])
    if 1 - F > 1e-6:
        nbadself += 1
log('accepted QT groups', len(accQT), 'failing alone (must be 0):', nbadself)
bx = collections.defaultdict(list)
bz = collections.defaultdict(list)
for G in accQT:
    bx[G['kx']].append(G)
    bz[G['kz']].append(G)
log('accepted QT distinct X keys', len(bx), 'Z keys', len(bz), 'x pure X keys', len(UX), 'Z keys', len(UZ))
for kx in bx:
    for (sh, ah) in UX:
        k = kx ^ sh
        if k not in cache_X:
            cache_X[k] = None
for kz in bz:
    for (sh, bh) in UZ:
        k = (kz[0] ^ sh, kz[1])
        if k not in cache_Z:
            cache_Z[k] = None
log('keys to decode X', sum(v is None for v in cache_X.values()), 'Z', sum(v is None for v in cache_Z.values()))
decode_keys()


def add_fail(G1, G2, tag, F, gX, gZ):
    if nonlin(G1, G2):
        return
    W = G1['W'] * G2['W'] - sum(w * G2['locw'].get(l, 0.0) for l, w in G1['locw'].items())
    if W > 0:
        FAILS.append(dict(tag=tag, F=F, gX=gX, gZ=gZ, g=min(gX, gZ), W=W, m1=G1['members'][:5], m2=G2['members'][:5]))


nfx = nfz = 0
todo = {}
for kx, Gs in bx.items():
    p0 = cache_X[kx][0]
    for (sh, ah) in UX:
        pX, gX = cache_X[kx ^ sh]
        if pX != p0 ^ ah:
            nfx += 1
            for G in Gs:
                for i in ux[(sh, ah)]:
                    todo[(id(G), i)] = (G, i)
for kz, Gs in bz.items():
    p0 = cache_Z[kz][0]
    for (sh, bh) in UZ:
        pZ, gZ = cache_Z[(kz[0] ^ sh, kz[1])]
        if pZ != p0 ^ bh:
            nfz += 1
            for G in Gs:
                for i in uz[(sh, bh)]:
                    todo[(id(G), i)] = (G, i)
# full evaluation (both sectors, fidelity with the path's psi) of every pair whose sector decision changed
for G, i in todo.values():
    combine(G, qf_groups[i], 'QTacc x pure')
flush()
log('QT accepted x pure: failing X key pairs', nfx, 'Z key pairs', nfz, 'fails so far', len(FAILS))
# 2b. QT path x catalyst-side Q-free: acceptance recomputed
for G1 in qt_groups:
    if G1['fin'] is None:
        continue
    partners = catG if G1['acc'] else sorted(k for k in rescuers(G1) if not qf_groups[k]['pure'])
    for k in partners:
        combine(G1, qf_groups[k], 'QT x QFcat')
flush()
log('QT x QF-cat done: accepted combos', dict(NACC), 'fails', len(FAILS))
json.dump(dict(nacc=dict(NACC), fails=FAILS, n_keys_X=len(cache_X), n_keys_Z=len(cache_Z),
               A_by_tag={t: sum(f['W'] for f in FAILS if f['tag'] == t) for t in set(f['tag'] for f in FAILS)}),
          open(stem + '.pairs_py.json', 'w'), default=float)
log('total fails', len(FAILS), 'A/p^2 =', sum(f['W'] for f in FAILS) / float(proto['p']) ** 2)
