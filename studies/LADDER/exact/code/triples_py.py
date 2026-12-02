"""LADDER exact (triples_py): every triple of one fault that touches Q (a path of it) and two Q-free catalyst-side
faults that together turn its rejection into acceptance. Same lemma as pairs_py (two Q-free members add their flips).

Original pairs_py doc: every fault pair with at least one Q-free member (and no real-time decoder fed by both), evaluated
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
MAXC = int(os.environ.get('MAXC', '400'))
MAXEX = int(os.environ.get('MAXEX', '2'))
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
        F = float(fidelity(psi[None, :], np.array([aa]), np.array([bb]))[0])
        if 1 - F > 1e-6:
            W = G1['W'] * G2['W'] - sum(w * G2['locw'].get(l, 0.0) for l, w in G1['locw'].items())
            if W <= 0:
                continue
            FAILS.append(dict(tag=tag, F=F, gX=gX, gZ=gZ, g=min(gX, gZ), W=W, m1=G1['members'][:5], m2=G2['members'][:5]))
    PEND.clear()


PEND = []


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
    """QF groups that can turn the rejected object G into an accepted one: they must cancel a fired catalyst detector
    of G or change its final string (one single Q-free fault adds its flips; acceptance needs every rejecting detector
    gone, so a rescuer cancels at least one fired detector or flips the final string)."""
    s = set(finflip)
    for d, v in G['catd'].items():
        if v % P.det_mod[d]:
            s.update(inv.get((d, (-v) % P.det_mod[d]), ()))
    return s



# 3. rejected QT path x two catalyst-side Q-free faults
def nonlin3(Gs):
    ds = [dict(G['rep']['dfl']) for G in Gs]
    sh = set()
    for i in range(len(ds)):
        for k in range(i + 1, len(ds)):
            if Gs[i]['rep']['decs'] & Gs[k]['rep']['decs']:
                return True                 # conservative: any decoder fed by two members goes to the engine
    return False


def fails3(G, g1, g2):
    catd = dict(G['catd'])
    for gg in (g1, g2):
        for d, v in gg['catd'].items():
            catd[d] = (catd.get(d, 0) + v) % P.det_mod[d]
    fin = tuple((x + y + z) % 3 for x, y, z in zip(G['fin'], g1['rep']['dfin'], g2['rep']['dfin']))
    if not accepted(catd, fin):
        return
    if nonlin3([G, g1, g2]):
        NACC['nonlinear decoder (skipped)'] += 1
        return
    pat = pattern_of(catd)
    kx, kz = G['sX'] ^ g1['sX'] ^ g2['sX'], (G['sZ'] ^ g1['sZ'] ^ g2['sZ'], pat)
    if kx not in cache_X:
        cache_X[kx] = None
    if kz not in cache_Z:
        cache_Z[kz] = None
    PEND3.append((G, g1, g2, kx, kz, G['rep']['a'] ^ g1['rep']['a'] ^ g2['rep']['a'],
                  G['rep']['b'] ^ g1['rep']['b'] ^ g2['rep']['b']))
    NACC['accepted triples'] += 1


PEND3 = []
FAIL3 = []


def flush3():
    decode_keys()
    for (G, g1, g2, kx, kz, a, b) in PEND3:
        pX, gX = cache_X[kx]
        pZ, gZ = cache_Z[kz]
        F = float(fidelity(G['psi'][None, :], np.array([a ^ pX]), np.array([b ^ pZ]))[0])
        if 1 - F > 1e-6:
            W = G['W'] * g1['W'] * g2['W']
            FAIL3.append(dict(F=F, gX=gX, gZ=gZ, g=min(gX, gZ), W=W, m=G['members'][:3], m1=g1['members'][:3],
                              m2=g2['members'][:3]))
    PEND3.clear()


ncand = collections.Counter()
for G in qt_groups:
    if G['fin'] is None or G['acc']:
        continue
    fired = {d: v for d, v in G['catd'].items() if v % P.det_mod[d]}
    # the two helpers must leave at most one fired slot per series: count the excess
    per = collections.Counter(P.det_series[d] for d in fired if d in P.det_series)
    excess = sum(c - 1 for c in per.values() if c > 1) + sum(1 for d in fired if d in P.ps_dets)
    if excess > MAXEX:
        ncand['excess>%d' % MAXEX] += 1
        continue
    # N1 family: the only rejection reason is one check series with exactly three fired slots (no PS detector, final
    # string fine); two Q-free helpers must each cancel a different fired slot of it
    ex_series = [s_ for s_, c in per.items() if c >= 2]
    if len(ex_series) != 1 or per[ex_series[0]] != 3 or any(d in P.ps_dets for d in fired) or             (G['fin'] is not None and not fin_ok(G['fin'])):
        ncand['not N1 shape'] += 1
        continue
    ds = sorted(d for d in fired if P.det_series.get(d) == ex_series[0])
    canc = {d: sorted(inv.get((d, (-fired[d]) % P.det_mod[d]), ())) for d in ds}
    ncand['examined'] += 1
    seen = set()
    for x in range(3):
        for y in range(x + 1, 3):
            for k1 in canc[ds[x]]:
                for k2 in canc[ds[y]]:
                    if k1 == k2:
                        continue
                    kk = (min(k1, k2), max(k1, k2))
                    if kk in seen:
                        continue
                    seen.add(kk)
                    fails3(G, qf_groups[kk[0]], qf_groups[kk[1]])
    if len(PEND3) > 200000:
        flush3()
flush3()
log('triples: QT groups', dict(ncand), 'accepted', dict(NACC), 'failing', len(FAIL3))
hi = [f for f in FAIL3 if f['g'] >= 85]
json.dump(dict(ncand=dict(ncand), nacc=dict(NACC), fails=FAIL3), open(stem + '.triples_py.json', 'w'), default=float)
p = float(proto['p'])
log('A3 (all) =', sum(f['W'] for f in FAIL3) / p ** 3, ' A3 (g >= 85 dB) =', sum(f['W'] for f in hi) / p ** 3,
    ' infid-weighted (g>=85):', sum(f['W'] * (1 - f['F']) for f in hi) / p ** 3)
