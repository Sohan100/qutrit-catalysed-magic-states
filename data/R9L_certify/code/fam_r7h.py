# Copy by agent R7H_transients: the hide role of families H, H2 and HX also takes the ancilla's reset fault and its
# one-qutrit faults (idle, Fourier gates) inside its cycle, any Pauli (ix = -1).  R7F's family took readout faults only.
# Core families for importance sampling with a natural background (agent R7F_lowP).
#
# A configuration x is the set of (location, Pauli) faults of one attempt. Natural law: every location i fires with
# rate r_i, Pauli uniform over its channel. A family m is a set of cores S (a few faults with a Pauli restriction per
# fault). The proposal q_m forces one core S drawn with mu(S) = rho(S) / R_m, rho(S) = prod_k r_k |allowed_k| / n_k,
# R_m = sum_S rho(S), and samples every other location naturally (engine forcemulti: a forced fault replaces the
# natural draw at its location). Then q_m(x) / p(x) = N_m(x) / R_m with N_m(x) the number of cores of m inside x.
# A mixture q = sum_m beta_m q_m gives the exact weight w(x) = 1 / sum_m beta_m N_m(x) / R_m, and
#   E_q[w g] = E_p[g 1{x holds a core of some family}]   (exact, no model).
#
# Families
#   X : X_L-type cores of the catalyst (v9 report, scratch/c18/xl_forced.py): one fault with a nonzero X part on each
#       qutrit of a minimum-weight X-logical support, all inside one catalyst window (between Z readouts) or split
#       over two adjacent windows (each window used at least once).
#   T : transient cores: 3 faults inside one local neighbourhood (scratch/c24/local/nbhd.py): the locations acting on
#       catalyst data qutrit q or on the ancilla of a check that holds q, over two consecutive check cycles and the
#       windows around them. Any Pauli.
#   H : hidden transients, a subset of T with roles: create and remove (faults with a nonzero Z part on q, one before
#       and one after the middle check tick of the pair) and hide (a readout fault on an X-check ancilla holding q in
#       the pair). Any order of draws is fine since containment is what counts.
import json, sys, os, itertools, math
import numpy as np

QUTRIT1 = {'TDEP1', 'TXERR', 'TZERR'}
NOISE1 = {'QDEP1', 'TDEP1', 'QXERR', 'TXERR', 'QZERR', 'TZERR'}
NOISE2 = {'QDEP2', 'TDEP2', 'HDEP2'}
NPAULI = {'QDEP1': 3, 'QDEP2': 15, 'QXERR': 1, 'QZERR': 1, 'TDEP1': 8, 'TDEP2': 80, 'TXERR': 2, 'TZERR': 2, 'HDEP2': 35}


def locmap(pir):
    out = []
    tick = -1
    for line in open(pir):
        f = line.split()
        if not f:
            continue
        if f[0] == 'TICK':
            tick += 1
            continue
        if f[0] in NOISE1:
            for q in f[2:]:
                out.append((tick, f[0], (int(q),), float(f[1])))
        elif f[0] in NOISE2:
            tg = [int(x) for x in f[2:]]
            for i in range(0, len(tg), 2):
                out.append((tick, f[0], (tg[i], tg[i + 1]), float(f[1])))
    return out


def all_paulis(op):
    """non-identity Paulis of a channel as 4-tuples, in engine order (noise_pauli)"""
    out = []
    for k in range(NPAULI[op]):
        p = [0, 0, 0, 0]
        if op == 'QDEP1':
            q = k + 1; p[0] = q & 1; p[1] = q >> 1
        elif op == 'QDEP2':
            q = k + 1; p = [q & 1, (q >> 1) & 1, (q >> 2) & 1, (q >> 3) & 1]
        elif op == 'QXERR':
            p[0] = 1
        elif op == 'QZERR':
            p[1] = 1
        elif op == 'TDEP1':
            q = k + 1; p[0] = q % 3; p[1] = q // 3
        elif op == 'TDEP2':
            q = k + 1; p = [q % 3, (q // 3) % 3, (q // 9) % 3, (q // 27) % 3]
        elif op == 'TXERR':
            p[0] = 1 + k
        elif op == 'TZERR':
            p[1] = 1 + k
        elif op == 'HDEP2':
            q = k + 1; p = [(q % 4) & 1, (q % 4) >> 1, (q // 4) % 3, (q // 4) // 3]
        out.append(tuple(p))
    return out


def qutrit_parts(op, tg, p):
    """{qutrit id: (x, z)} of a Pauli p at a location"""
    if op in QUTRIT1:
        return {tg[0]: (p[0], p[1])}
    if op == 'TDEP2':
        return {tg[0]: (p[0], p[1]), tg[1]: (p[2], p[3])}
    if op == 'HDEP2':
        return {tg[1]: (p[2], p[3])}
    return {}


def esym(r, k):
    """elementary symmetric polynomial e_k of the rates r"""
    e = np.zeros(k + 1); e[0] = 1.0
    for x in r:
        for j in range(k, 0, -1):
            e[j] += e[j - 1] * x
    return e[k]


def parse_cat(pir):
    cat = None; tick = -1; pend = None; checks = []; zmeas = []
    for line in open(pir):
        f = line.split()
        if not f:
            continue
        if f[0] == 'CATALYST':
            cat = [int(x) for x in f[4:]]
        elif f[0] == 'TICK':
            tick += 1
        elif f[0] == 'QLINK_CAT':
            pend = dict(typ=f[2], sup={int(a.split(':')[0]): int(a.split(':')[1]) for a in f[3:]})
            if f[2] == 'Z' and (not zmeas or zmeas[-1] != tick):
                zmeas.append(tick)
        elif f[0] in ('TM', 'TMX') and pend is not None:
            pend['anc'] = int(f[1]); pend['tick'] = tick; pend['basis'] = f[0]
            checks.append(pend); pend = None
    return cat, checks, zmeas


def build(pir, catjson=None, out=None):
    lm = locmap(pir)
    cat, checks, zmeas = parse_cat(pir)
    pos = {q: i for i, q in enumerate(cat)}
    n = len(cat)
    catj = json.load(open(catjson or (pir[:-4] + '.catalyst.json')))[0]
    HZ = np.array(json.loads(catj['HZ']) if isinstance(catj['HZ'], str) else catj['HZ'])
    sup = catj['min_weight_X_logical_supports']
    sup = json.loads(sup) if isinstance(sup, str) else sup
    # ---------------- family X (as xl_forced.py, independent nonzero X exponents)
    W = len(zmeas)
    comp = {}          # (i, w) -> list of [loc, frac]: frac = share of the channel's Paulis with nonzero X on qutrit i
    for loc, (t, op, tg, r) in enumerate(lm):
        if r <= 0:
            continue
        w = int(np.searchsorted(zmeas, t))
        if w >= W:
            continue
        P = all_paulis(op)
        for q in set(tg):
            if q not in pos:
                continue
            if op not in ('TDEP1', 'TDEP2', 'HDEP2'):
                continue
            if op == 'HDEP2' and tg[1] != q:
                continue
            m = sum(1 for p in P if qutrit_parts(op, tg, p).get(q, (0, 0))[0] != 0)
            comp.setdefault((pos[q], w), []).append([loc, m / len(P)])
    E = np.zeros((W, n))
    for (i, w), L in comp.items():
        E[w, i] = sum(lm[c[0]][3] * c[1] for c in L)
    single = []
    for w in range(W):
        for si, s in enumerate(sup):
            single.append([w, si, float(np.prod(E[w, s]))])
    split = []
    for w in range(W - 1):
        for si, s in enumerate(sup):
            a, b = E[w, s], E[w + 1, s]
            split.append([w, si, float(np.prod(a + b) - np.prod(a) - np.prod(b))])
    RX = sum(x[2] for x in single) + sum(x[2] for x in split)
    # XA: the same supports with every qutrit's fault in any window (deviations in between may be tolerated)
    Etot = E.sum(axis=0)
    xall = [[si, float(np.prod(Etot[s]))] for si, s in enumerate(sup)]
    RXA = sum(x[1] for x in xall)
    # ---------------- reset ticks of the check ancillas (agent R7H): last TR/TRX of the ancilla before its measurement
    resets = {}
    tick_ = -1
    for line in open(pir):
        f_ = line.split()
        if not f_:
            continue
        if f_[0] == 'TICK':
            tick_ += 1
            continue
        if f_[0] in ('TR', 'TRX'):
            for x in f_[1:]:
                resets.setdefault(int(x), []).append(tick_)
    def reset_tick(anc, tmeas):
        ts = [t for t in resets.get(anc, []) if t < tmeas]
        return max(ts) if ts else tmeas - 6
    # ---------------- neighbourhoods (nbhd.py)
    ctick = sorted(set(c['tick'] for c in checks))
    cyc = {t: [c for c in checks if c['tick'] == t] for t in ctick}
    nbs = []
    for i in range(len(ctick) - 1):
        t_lo = ctick[i - 1] if i >= 1 else -1
        t_hi = ctick[i + 2] if i + 2 < len(ctick) else 10 ** 9
        for qi in range(n):
            q = cat[qi]
            ancs = set(); xancs = set(); zancs = set()
            for t in (ctick[i], ctick[i + 1]):
                for ch in cyc[t]:
                    if qi in ch['sup']:
                        ancs.add(ch['anc'])
                        if ch['typ'] == 'X':
                            xancs.add((ch['anc'], ch['tick'], ch['basis']))
                        else:
                            zancs.add((ch['anc'], ch['tick'], ch['basis']))
            # agent R7H: t_lo itself is included: faults in the measurement tick of the check point before the pair
            # (the 2p resonator idle of the data, the reset of the next cycle's ancillas) come after that check
            locs = [l for l, (t, op, tg, r) in enumerate(lm) if r > 0 and t_lo <= t <= t_hi and
                    (op in QUTRIT1 | {'TDEP2', 'HDEP2'}) and
                    ((q in (tg if op != 'HDEP2' else tg[1:])) or (set(tg if op != 'HDEP2' else tg[1:]) & ancs))]
            rates = [lm[l][3] for l in locs]
            # roles for family H: middle tick = the later check tick of the pair
            tm = ctick[i + 1]
            create = []; remove = []; hide = []; createx = []; removex = []; hidez = []
            for l in locs:
                t, op, tg, r = lm[l]
                P = all_paulis(op)
                if q in (tg if op != 'HDEP2' else tg[1:]):
                    m = sum(1 for p in P if qutrit_parts(op, tg, p).get(q, (0, 0))[1] != 0) / len(P)
                    if m > 0:
                        (create if t < tm else remove).append([l, m])
                    mx = sum(1 for p in P if qutrit_parts(op, tg, p).get(q, (0, 0))[0] != 0) / len(P)
                    if mx > 0:
                        (createx if t < tm else removex).append([l, mx])
                for a, ta, bas in zancs:
                    if op in ('TXERR', 'TZERR', 'TDEP1') and tg[0] == a and t == ta:
                        ix = 0 if bas == 'TM' else 1
                        m = sum(1 for p in P if p[ix] != 0) / len(P)
                        if m > 0:
                            hidez.append([l, m, ix])
                    elif op in ('TXERR', 'TZERR', 'TDEP1') and tg[0] == a and reset_tick(a, ta) <= t < ta:
                        hidez.append([l, 1.0, -1])         # agent R7H
                # readout fault on an X-check ancilla of the pair in its measurement tick: a nonzero X part before a
                # TM, a nonzero Z part before a TMX (TXERR / TZERR / TDEP1)
                for a, ta, bas in xancs:
                    if op in ('TXERR', 'TZERR', 'TDEP1') and tg[0] == a and t == ta:
                        ix = 0 if bas == 'TM' else 1
                        m = sum(1 for p in P if p[ix] != 0) / len(P)
                        if m > 0:
                            hide.append([l, m, ix])
                    elif op in ('TXERR', 'TZERR', 'TDEP1') and tg[0] == a and reset_tick(a, ta) <= t < ta:
                        hide.append([l, 1.0, -1])          # agent R7H: reset and one-qutrit faults of the ancilla
            RH = (sum(lm[a][3] * fa for a, fa in create) * sum(lm[b][3] * fb for b, fb in remove) *
                  sum(lm[c][3] * fc for c, fc, _ in hide))
            # H2: a transient that lives across both check ticks of the pair, both detections hidden
            c1, c2 = ctick[i], ctick[i + 1]
            create2 = [e for e in create if lm[e[0]][0] < c1]
            remove2 = [e for e in remove if lm[e[0]][0] > c2]
            hide1 = [e for e in hide if lm[e[0]][0] == c1 or (e[2] < 0 and lm[e[0]][0] < c1)]
            hide2 = [e for e in hide if lm[e[0]][0] == c2 or (e[2] < 0 and c1 <= lm[e[0]][0] < c2)]
            RH2 = (sum(lm[a][3] * fa for a, fa in create2) * sum(lm[b][3] * fb for b, fb in remove2) *
                   sum(lm[c][3] * fc for c, fc, _ in hide1) * sum(lm[c][3] * fc for c, fc, _ in hide2))
            RHX = (sum(lm[a][3] * fa for a, fa in createx) * sum(lm[b][3] * fb for b, fb in removex) *
                   sum(lm[c][3] * fc for c, fc, _ in hidez))
            nbs.append(dict(pair=i, q=qi, t_lo=t_lo, t_hi=t_hi, locs=locs, R3=float(esym(rates, 3)),
                            L=float(sum(rates)), create=create, remove=remove, hide=hide, RH=float(RH),
                            create2=create2, remove2=remove2, hide1=hide1, hide2=hide2, RH2=float(RH2),
                            createx=createx, removex=removex, hidez=hidez, RHX=float(RHX)))
    RT = sum(nb['R3'] for nb in nbs)
    RHt = sum(nb['RH'] for nb in nbs)
    RH2t = sum(nb['RH2'] for nb in nbs)
    RHXt = sum(nb['RHX'] for nb in nbs)
    fam = dict(pir=pir, n=n, cat=cat, zmeas=zmeas, W=W, sup=sup, comp={'%d,%d' % k: v for k, v in comp.items()},
               single=single, split=split, RX=RX, xall=xall, RXA=RXA, ctick=ctick, nbs=nbs, RT=RT, RH=RHt, RH2=RH2t, RHX=RHXt,
               L_total=float(sum(x[3] for x in lm)), nloc=len(lm))
    if out:
        json.dump(fam, open(out, 'w'))
    return fam


class Families:
    def __init__(self, fam, pir=None):
        if isinstance(fam, str):
            self._famfile = fam
            fam = json.load(open(fam))
        self.f = fam
        self.lm = locmap(pir or fam['pir'])
        self.n = fam['n']; self.W = fam['W']
        self.comp = {tuple(int(a) for a in k.split(',')): v for k, v in fam['comp'].items()}
        self.pos = {q: i for i, q in enumerate(fam['cat'])}
        # location -> (catalyst position, window) entries for X counting
        self.xloc = {}
        for (i, w), L in self.comp.items():
            for loc, frac in L:
                self.xloc.setdefault(loc, []).append((i, w))
        self.nbs = fam['nbs']
        self.loc_nb = {}
        for j, nb in enumerate(self.nbs):
            for l in nb['locs']:
                self.loc_nb.setdefault(l, []).append(j)
        self.hrole = []
        for nb in self.nbs:
            self.hrole.append(({a for a, _ in nb['create']}, {b for b, _ in nb['remove']}, {c: ix for c, _, ix in nb['hide']}))
        self.h2role = []
        for nb in self.nbs:
            self.h2role.append(({a for a, _ in nb.get('create2', [])}, {b for b, _ in nb.get('remove2', [])},
                                {c: ix for c, _, ix in nb.get('hide1', [])}, {c: ix for c, _, ix in nb.get('hide2', [])}))
        self.hxrole = []
        for nb in self.nbs:
            self.hxrole.append(({a for a, _ in nb.get('createx', [])}, {b for b, _ in nb.get('removex', [])},
                                {c: ix for c, _, ix in nb.get('hidez', [])}))
        self.R = {'X': fam['RX'], 'T': fam['RT'], 'H': fam['RH'], 'H2': fam.get('RH2', 0.0), 'HX': fam.get('RHX', 0.0),
                  'XA': fam.get('RXA', 0.0)}
        # agent R7H: family P (famp.py), entries in <key>.p.json beside <key>.fam.json
        self.P = None
        pf = getattr(self, '_famfile', None)
        if pf and pf.endswith('.fam.json') and os.path.exists(pf[:-9] + '.p.json'):
            from famp import PFam
            self.P = PFam(pir or fam['pir'], json.load(open(pf[:-9] + '.p.json')))
            self.R['P'] = self.P.R
        # agent R7H: family S (fams.py, hidden single crossings), entries in <key>.s.json
        self.S = None
        if pf and pf.endswith('.fam.json') and os.path.exists(pf[:-9] + '.s.json'):
            from fams import SFam
            self.S = SFam(pir or fam['pir'], json.load(open(pf[:-9] + '.s.json')))
            self.R['S'] = self.S.R
        # agent R8G: family Q (famq.py, outer-code X chains in the pass), entries in <key>.q.json
        self.Q = None
        if pf and pf.endswith('.fam.json') and os.path.exists(pf[:-9] + '.q.json'):
            from famq import QFam
            self.Q = QFam(json.load(open(pf[:-9] + '.q.json')))
            self.R['Q4'] = self.Q.R['Q4']; self.R['Q5'] = self.Q.R['Q5']

    # ------------------------------------------------------------------ containment counts
    def counts(self, fl):
        """fl: list of [loc, p0, p1, p2, p3] (engine logf). Returns dict family -> number of cores inside."""
        out = {'X': 0, 'T': 0, 'H': 0, 'H2': 0, 'HX': 0, 'XA': 0, 'P': 0, 'S': 0, 'Q4': 0, 'Q5': 0}
        if getattr(self, 'Q', None) is not None:
            out.update(self.Q.count(fl))
        if self.P is not None:
            out['P'] = self.P.count(fl)
        if getattr(self, 'S', None) is not None:
            out['S'] = self.S.count(fl)
        # X: c[(i, w)] = number of faults with nonzero X part on catalyst position i inside window w
        c = {}
        for f in fl:
            loc = f[0]
            if loc in self.xloc:
                t, op, tg, r = self.lm[loc]
                parts = qutrit_parts(op, tg, f[1:5])
                for (i, w) in self.xloc[loc]:
                    q = self.f['cat'][i]
                    if parts.get(q, (0, 0))[0] != 0:
                        c[(i, w)] = c.get((i, w), 0) + 1
        if c:
            for w, si, _ in self.f['single']:
                s = self.f['sup'][si]
                v = 1
                for i in s:
                    v *= c.get((i, w), 0)
                    if not v:
                        break
                out['X'] += v
            for w, si, _ in self.f['split']:
                s = self.f['sup'][si]
                a = [c.get((i, w), 0) for i in s]; b = [c.get((i, w + 1), 0) for i in s]
                out['X'] += int(np.prod([x + y for x, y in zip(a, b)]) - np.prod(a) - np.prod(b))
            ctot = {}
            for (i, w), v in c.items():
                ctot[i] = ctot.get(i, 0) + v
            for si, _ in self.f.get('xall', []):
                v = 1
                for i in self.f['sup'][si]:
                    v *= ctot.get(i, 0)
                    if not v:
                        break
                out['XA'] += v
        # T and H
        per = {}
        locs = {f[0]: f for f in fl}
        for loc in locs:
            for j in self.loc_nb.get(loc, ()):
                per.setdefault(j, []).append(loc)
        for j, L in per.items():
            k = len(L)
            if k >= 3:
                out['T'] += k * (k - 1) * (k - 2) // 6
                cr, rm, hd = self.hrole[j]
                q = self.f['cat'][self.nbs[j]['q']]
                # roles need the Pauli restriction: create/remove nonzero Z part on q, hide nonzero X part
                def zq(l):
                    t, op, tg, r = self.lm[l]
                    return qutrit_parts(op, tg, locs[l][1:5]).get(q, (0, 0))[1] != 0
                def xh(l):
                    return hd[l] < 0 or locs[l][1 + hd[l]] != 0
                nc = sum(1 for l in L if l in cr and zq(l)); nr = sum(1 for l in L if l in rm and zq(l))
                nh = sum(1 for l in L if l in hd and xh(l))
                out['H'] += nc * nr * nh
                cx, rx, hz = self.hxrole[j]
                if cx and rx and hz:
                    def xq(l):
                        t, op, tg, r = self.lm[l]
                        return qutrit_parts(op, tg, locs[l][1:5]).get(q, (0, 0))[0] != 0
                    nhz = sum(1 for l in L if l in hz and (hz[l] < 0 or locs[l][1 + hz[l]] != 0))
                    if nhz:
                        out['HX'] += sum(1 for l in L if l in cx and xq(l)) * sum(1 for l in L if l in rx and xq(l)) * nhz
                c2, r2, h1, h2 = self.h2role[j]
                if c2 and r2 and h1 and h2:
                    n1 = sum(1 for l in L if l in h1 and (h1[l] < 0 or locs[l][1 + h1[l]] != 0))
                    n2 = sum(1 for l in L if l in h2 and (h2[l] < 0 or locs[l][1 + h2[l]] != 0))
                    if n1 and n2:
                        out['H2'] += (sum(1 for l in L if l in c2 and zq(l)) * sum(1 for l in L if l in r2 and zq(l)) * n1 * n2)
        return out

    # ------------------------------------------------------------------ sampling
    def _draw_pauli(self, rng, loc, pred=None):
        t, op, tg, r = self.lm[loc]
        P = all_paulis(op)
        if pred is not None:
            P = [p for p in P if pred(op, tg, p)]
        return list(P[rng.integers(len(P))])

    def sample_X(self, rng):
        sg = self.f['single']; sp = self.f['split']
        ws = np.array([x[2] for x in sg]); wp = np.array([x[2] for x in sp])
        S1, S2 = ws.sum(), wp.sum()
        if rng.random() < S1 / (S1 + S2):
            w, si, _ = sg[rng.choice(len(sg), p=ws / S1)]
            s = self.f['sup'][si]; wins = [w] * len(s)
        else:
            w, si, _ = sp[rng.choice(len(sp), p=wp / S2)]
            s = self.f['sup'][si]
            # each qutrit in window w or w+1 with odds E_w : E_{w+1}, not all in one window
            Ew = [sum(self.lm[l][3] * fr for l, fr in self.comp.get((i, w), [])) for i in s]
            Ew1 = [sum(self.lm[l][3] * fr for l, fr in self.comp.get((i, w + 1), [])) for i in s]
            pr = np.array(Ew1) / (np.array(Ew) + np.array(Ew1))
            while True:
                pick = rng.random(len(s)) < pr
                if 0 < pick.sum() < len(s):
                    break
            wins = [w + int(b) for b in pick]
        faults = []
        for k, i in enumerate(s):
            L = self.comp[(i, wins[k])]
            pr = np.array([self.lm[l][3] * fr for l, fr in L]); j = rng.choice(len(L), p=pr / pr.sum())
            loc = L[j][0]; q = self.f['cat'][i]
            faults.append([loc] + self._draw_pauli(rng, loc, lambda op, tg, p: qutrit_parts(op, tg, p).get(q, (0, 0))[0] != 0))
        return faults

    def sample_XA(self, rng):
        xa = self.f['xall']
        ws = np.array([x[1] for x in xa]); si = xa[rng.choice(len(xa), p=ws / ws.sum())][0]
        faults = []
        for i in self.f['sup'][si]:
            L = [(l, fr) for w in range(self.W) for l, fr in self.comp.get((i, w), [])]
            pr = np.array([self.lm[l][3] * fr for l, fr in L]); j = rng.choice(len(L), p=pr / pr.sum())
            loc = L[j][0]; q = self.f['cat'][i]
            faults.append([loc] + self._draw_pauli(rng, loc, lambda op, tg, p: qutrit_parts(op, tg, p).get(q, (0, 0))[0] != 0))
        if len(set(f[0] for f in faults)) < len(faults):
            return self.sample_XA(rng)
        return faults

    def _triple(self, rng, locs):
        r = np.array([self.lm[l][3] for l in locs]); c = np.cumsum(r)
        while True:
            pick = [locs[int(np.searchsorted(c, rng.random() * c[-1], side='right'))] for _ in range(3)]
            if len(set(pick)) == 3:
                return pick

    def sample_T(self, rng):
        w = np.array([nb['R3'] for nb in self.nbs])
        j = rng.choice(len(w), p=w / w.sum())
        return [[l] + self._draw_pauli(rng, l) for l in self._triple(rng, self.nbs[j]['locs'])]

    def sample_H(self, rng):
        w = np.array([nb['RH'] for nb in self.nbs])
        while True:
            j = rng.choice(len(w), p=w / w.sum())
            nb = self.nbs[j]; q = self.f['cat'][nb['q']]
            out = []
            for role, zpart in ((nb['create'], True), (nb['remove'], True), (nb['hide'], False)):
                pr = np.array([self.lm[e[0]][3] * e[1] for e in role]); k = rng.choice(len(role), p=pr / pr.sum())
                l = role[k][0]
                if zpart:
                    out.append([l] + self._draw_pauli(rng, l, lambda op, tg, p: qutrit_parts(op, tg, p).get(q, (0, 0))[1] != 0))
                else:
                    ix = role[k][2]
                    out.append([l] + self._draw_pauli(rng, l, (lambda op, tg, p: p[ix] != 0) if ix >= 0 else None))
            if len(set(f[0] for f in out)) == 3:
                return out

    def sample_H2(self, rng):
        w = np.array([nb['RH2'] for nb in self.nbs])
        j = rng.choice(len(w), p=w / w.sum())
        nb = self.nbs[j]; q = self.f['cat'][nb['q']]
        out = []
        for role, zpart in ((nb['create2'], True), (nb['remove2'], True), (nb['hide1'], False), (nb['hide2'], False)):
            pr = np.array([self.lm[e[0]][3] * e[1] for e in role]); k = rng.choice(len(role), p=pr / pr.sum())
            l = role[k][0]
            if zpart:
                out.append([l] + self._draw_pauli(rng, l, lambda op, tg, p: qutrit_parts(op, tg, p).get(q, (0, 0))[1] != 0))
            else:
                ix = role[k][2]
                out.append([l] + self._draw_pauli(rng, l, (lambda op, tg, p: p[ix] != 0) if ix >= 0 else None))
        if len(set(f[0] for f in out)) < 4:
            return self.sample_H2(rng)
        return out

    def sample_HX(self, rng):
        w = np.array([nb['RHX'] for nb in self.nbs])
        j = rng.choice(len(w), p=w / w.sum())
        nb = self.nbs[j]; q = self.f['cat'][nb['q']]
        out = []
        for role, xpart in ((nb['createx'], True), (nb['removex'], True), (nb['hidez'], False)):
            pr = np.array([self.lm[e[0]][3] * e[1] for e in role]); k = rng.choice(len(role), p=pr / pr.sum())
            l = role[k][0]
            if xpart:
                out.append([l] + self._draw_pauli(rng, l, lambda op, tg, p: qutrit_parts(op, tg, p).get(q, (0, 0))[0] != 0))
            else:
                ix = role[k][2]
                out.append([l] + self._draw_pauli(rng, l, (lambda op, tg, p: p[ix] != 0) if ix >= 0 else None))
        if len(set(f[0] for f in out)) < 3:
            return self.sample_HX(rng)
        return out

    def sample_P(self, rng):
        return self.P.sample(rng)

    def sample_S(self, rng):
        return self.S.sample(rng)

    def sample_Q4(self, rng):
        return self.Q.sample(rng, 'Q4')

    def sample_Q5(self, rng):
        return self.Q.sample(rng, 'Q5')

    def weight(self, cnt, beta):
        s = sum(beta[m] * cnt[m] / self.R[m] for m in beta if beta[m] > 0)
        return 1.0 / s if s > 0 else 0.0


if __name__ == '__main__':
    pir, out = sys.argv[1], sys.argv[2]
    fam = build(pir, out=out)
    nbL = [nb['L'] for nb in fam['nbs']]
    print('%s: nloc %d L %.3f | X: W %d, %d supports, R_X %.3e | T: %d neighbourhoods, L %.4f..%.4f, R_T %.3e | H: R_H %.3e | H2: %.3e | HX: %.3e | XA: %.3e' % (
        os.path.basename(pir), fam['nloc'], fam['L_total'], fam['W'], len(fam['sup']), fam['RX'], len(fam['nbs']),
        min(nbL), max(nbL), fam['RT'], fam['RH'], fam['RH2'], fam['RHX'], fam['RXA']))
