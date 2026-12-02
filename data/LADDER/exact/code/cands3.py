"""LADDER exact: the fault pairs that need the engine, after the rejection rules W' and C (proofs in EXACT.md).

cands3 = cands2 plus: (1) a pair that feeds one real-time decoder needs the engine only if that decoder corrects
differently than for each fault alone (rtdec.py); otherwise lemma 1/2 holds and pairs_py.py settles it. (2) rule W'
(symmetric witness): the pair surely fires every slot of a check that one fault fires in all its paths and the other
never touches; with two such slots on one check the pair is rejected (no partial C-hat, linear decoders).

Engine pairs are the pairs that a Python superposition cannot settle: both faults touch Q, or both feed one real-time
decoder. Among them we drop every pair that is rejected in all paths by one of these rules.

Rule W (witness). Each fault v that is rejected alone in all its sampled paths has rejection reasons that hold in every
path: a copy flag that fires (a qubit record, so only a frame flip can change it), or a catalyst check series with at
least two fired slots. A helper h rescues a flag reason only if h's frame flips a record of that flag detector. For a
series reason with fired slot set S, when neither fault applies C-hat to part of a layer, every catalyst error in Q is a
Pauli (or a full-layer C-hat_L, which only negates Paulis), syndromes add, and h changes slot k only if h alone fires slot
k (in some path) or h's frame flips a record of slot k. So the pair still fires at least |S \\ T(h)| slots of that check
(T(h) = the detectors h alone fires in any path or whose records it flips); with |S \\ T(h)| >= 2 it is rejected. The
pair is rejected if v (either fault) has a reason that the other cannot rescue.

Rule C (causal). Let e1 precede e2. Before e2's first Q contact q2 (or the tick of a real-time decoder it feeds) the Q
state, random choices and ideal records are e1's alone, and e2 only adds frame flips. If every path of e1 is rejected by
detectors that tick before q2 after adding e2's frame flips, the pair is rejected.

    python3 cands2.py <pir> <singles.idx.json> <out stem> <jsonl> [<jsonl> ...]
"""
import collections, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from faultdb import FaultDB  # noqa: E402
from pircat import INF  # noqa: E402
from rtdec import RtDecoders  # noqa: E402

pir, idxp, stem = sys.argv[1:4]
shots = sys.argv[4:]
t0 = time.time()


def log(*a):
    print('[%.0fs]' % (time.time() - t0), *a, flush=True)


F = FaultDB(pir, idxp, shots)
P = F.P
n = F.n
log('loaded', n)
# layer of each CC (tick, control) -> layer id (gate, r) from the protocol's layer table, and its 9 targets
proto = json.load(open(pir[:-4] + '.protocol.json'))
layer_of = {}
lay_targets = collections.defaultdict(set)
tick = -1
for line in open(pir):
    f = line.split()
    if not f:
        continue
    if f[0] == 'TICK':
        tick += 1
        continue
    if f[0] == 'CC':
        for i in range(1, len(f), 3):
            r, qq, tq = int(f[i]), int(f[i + 1]), int(f[i + 2])
            L = [L for L in proto['layers'] if int(L['r']) == r and int(L['t0']) <= tick < int(L['t1'])]
            assert len(L) == 1, (tick, r)
            lid = (int(L[0]['gate']), r)
            layer_of[(tick, qq)] = lid
            lay_targets[lid].add(tq)
assert all(len(v) == 9 for v in lay_targets.values()), 'layer parse'
# fault Q types
qtype = ['free'] * n
for j in range(n):
    if not F.qt[j]:
        continue
    cpos = collections.defaultdict(set)
    for p in F.paths[j]:
        for d in p['rows'][:1]:
            for e in d.get('ft', '').split():
                if e[0] == 'C':
                    t, pos, qq = (int(x) for x in e[1:].split(':'))
                    cpos[layer_of[(t, qq)]].add(pos)
    if not cpos:
        qtype[j] = 'pauli'
    elif all(len(v) == 9 for v in cpos.values()):
        qtype[j] = 'clayer'
    else:
        qtype[j] = 'cpart'
log('Q types', collections.Counter(qtype))
# detectors whose records a fault's frame flips
rec_dets = collections.defaultdict(set)
for d, terms in P.det_terms.items():
    for c, r in terms:
        rec_dets[r].add(d)
flag = set(d for d in P.det_tags if 'FLAG' in P.det_tags[d])
T = []
for j in range(n):
    s = set()
    for p in F.paths[j]:
        s.update(p['dv'].keys())
    for r in (F.rf[j] or {}):
        s |= rec_dets[r]
    T.append(s)
# per series: dets fired in every path (Rc) and dets possibly changed (Uc = fired in some path or frame-touched)
Rc, Uc, Rflag = [], [], []
for j in range(n):
    allp = None
    for p in F.paths[j]:
        fd = set(p['dv'].keys())
        allp = fd if allp is None else allp & fd
    rc = collections.defaultdict(set)
    for d in allp or ():
        s_ = P.det_series.get(d)
        if s_ is not None:
            rc[s_].add(d)
    uc = collections.defaultdict(set)
    for d in T[j]:
        s_ = P.det_series.get(d)
        if s_ is not None:
            uc[s_].add(d)
    Rc.append(dict(rc))
    Uc.append(dict(uc))
    Rflag.append(set(allp or ()) & flag)
RD = RtDecoders(pir)


def wprime(j1, j2):
    """True if rule W' rejects the pair (decoders linear)"""
    for d in Rflag[j1]:
        if d not in T[j2]:
            return True
    for d in Rflag[j2]:
        if d not in T[j1]:
            return True
    if qtype[j1] == 'cpart' or qtype[j2] == 'cpart':
        return False
    for c in set(Rc[j1]) | set(Rc[j2]):
        sure = (Rc[j1].get(c, set()) - Uc[j2].get(c, set())) | (Rc[j2].get(c, set()) - Uc[j1].get(c, set()))
        if len(sure) >= 2:
            return True
    return False


# robust reasons of faults rejected alone in all paths
reasons = [None] * n
for j in range(n):
    if any(p['acc'] for p in F.paths[j]):
        continue
    fl = None
    ser = None
    for p in F.paths[j]:
        fd = set(d for d, v in p['dv'].items())
        f1 = fd & flag
        fl = f1 if fl is None else fl & f1
        sc = collections.defaultdict(set)
        for d in fd:
            s_ = P.det_series.get(d)
            if s_ is not None:
                sc[s_].add(d)
        sc = {k: v for k, v in sc.items() if len(v) >= 2}
        if ser is None:
            ser = sc
        else:
            ser = {k: v & sc[k] for k, v in ser.items() if k in sc}
            ser = {k: v for k, v in ser.items() if len(v) >= 2}
    reasons[j] = (sorted(fl or ()), [sorted(v) for v in (ser or {}).values()])
nrob = sum(1 for r in reasons if r is not None and (r[0] or r[1]))
log('faults rejected in all paths', sum(r is not None for r in reasons), 'with a robust reason', nrob)
qeff = []
for j in range(n):
    qv = F.q[j]
    for d in F.decs[j]:
        qv = min(qv, P.dec_tick[d])
    qeff.append(qv)
need = [j for j in range(n) if F.qt[j] or F.decs[j]]
needset = set(need)
by_det = collections.defaultdict(set)
for j in need:
    for d in T[j]:
        by_det[d].add(j)
cpart = set(j for j in need if qtype[j] == 'cpart')


def survivors(v):
    """faults h (in need) for which v's robust reasons do not reject the pair; None = all"""
    r = reasons[v]
    if r is None or not (r[0] or r[1]):
        return None
    out = None
    for d in r[0]:                      # flag: only a frame flip of that detector's records rescues
        s = set(h for h in by_det.get(d, ()) if d in T[h])
        out = s if out is None else out & s
    if r[1] and qtype[v] != 'cpart':
        for S in r[1]:
            cnt = collections.Counter()
            for d in S:
                for h in by_det.get(d, ()):
                    cnt[h] += 1
            s = set(h for h, c in cnt.items() if len(S) - c <= 1) | cpart
            out = s if out is None else out & s
    return out


dec_users = collections.defaultdict(set)
for j in need:
    for d in F.decs[j]:
        dec_users[d].add(j)
surv = {}
for j in need:
    surv[j] = survivors(j)
log('survivor sets built')
order = sorted(need, key=lambda j: (F.order[j], j))
pos = {j: i for i, j in enumerate(order)}
R = {j: max(p['rej'] for p in F.paths[j]) for j in need}
cnt = collections.Counter()
pairs = []
qtset = set(j for j in need if F.qt[j])
for j1 in order:
    s1 = surv[j1]
    later = [h for h in order[pos[j1] + 1:]]
    if F.qt[j1]:
        cand = set(h for h in later if F.qt[h]) if s1 is None else set(h for h in s1 if h in qtset and pos[h] > pos[j1])
    else:
        cand = set()
    for d in F.decs[j1]:
        cand |= set(h for h in dec_users[d] if pos[h] > pos[j1])
    for j2 in cand:
        if F.order[j1] == F.order[j2]:
            continue                       # same location: not a two-fault event
        nonlin = bool(F.decs[j1] & F.decs[j2]) and RD.nonlinear(F.rf[j1] or {}, F.rf[j2] or {})
        if not (F.qt[j1] and F.qt[j2]) and not nonlin:
            cnt['python (lemma 1/2)'] += 1
            continue
        if not nonlin and wprime(j1, j2):
            cnt["rule W'"] += 1
            continue
        # rule C: e1 rejected before e2's first contact, e2's frame flips added
        if R[j1] < qeff[j2]:
            ok = True
            fr2 = {d: v for d, v in F.paths[j2][0]['dv'].items() if P.det_tick[d] < qeff[j2]}
            for p in F.paths[j1]:
                dv = {d: v for d, v in p['dv'].items() if P.det_tick[d] < qeff[j2]}
                for d, v in fr2.items():
                    dv[d] = (dv.get(d, 0) + v) % P.det_mod[d]
                if P.reject_tick([d for d, v in dv.items() if v], True, before=qeff[j2]) >= INF:
                    ok = False
                    break
            if ok:
                cnt['rule C'] += 1
                continue
        cnt['nonlinear decoder' if nonlin else 'both touch Q'] += 1
        pairs.append((j1, j2))
cnt['engine pairs'] = len(pairs)
log(dict(cnt))
json.dump(dict(summary=dict(cnt), qtype=qtype, pairs=pairs), open(stem + '.cands3.json', 'w'))
