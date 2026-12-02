"""LADDER exact: candidate pairs that need the engine (both faults touch Q, or both feed one real-time decoder), after the
causal rejection rule.

Rule (proof in EXACT.md). Let e1 precede e2 in execution order. Up to e2's first Q contact q2 (its first fold, control-X
CC, pending target Pauli, or the tick of a real-time decoder that reads a record it flips) the engine's Q state, its
random choices and the ideal record values are those of e1 alone, and e2 only adds its own frame flips. So if in every
path of e1 the tl2s rule already rejects on detectors that tick before q2, and e2's frame flips cancel none of the fired
detectors of that path, the pair is rejected in every path.

    python3 cands.py <pir> <singles.idx.json> <out stem> <jsonl> [<jsonl> ...]
Writes <stem>.cands.json: list of [j1, j2] (j1 earlier) and a summary.
"""
import collections, json, os, sys, time
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from faultdb import FaultDB  # noqa: E402
from pircat import INF  # noqa: E402

pir, idxp, stem = sys.argv[1:4]
shots = sys.argv[4:]
STORE = os.environ.get('STORE', '0') == '1'
t0 = time.time()
F = FaultDB(pir, idxp, shots)
P = F.P
n = F.n
print('loaded', n, 'faults in %.0fs' % (time.time() - t0), flush=True)
# effective first influence on Q for each fault
qeff = []
for j in range(n):
    q = F.q[j]
    for d in F.decs[j]:
        q = min(q, P.dec_tick[d])
    qeff.append(q)
# frame detector values before qeff (catalyst series and PS detectors only matter for rejection)
catdet = set(P.det_series) | P.ps_dets
fr = []
bad_frame = 0
for j in range(n):
    vals = None
    for p in F.paths[j]:
        v = {d: x for d, x in p['dv'].items() if P.det_tick[d] < qeff[j] and d in catdet}
        if vals is None:
            vals = v
        elif v != vals:
            bad_frame += 1
            break
    fr.append(vals or {})
print('faults whose pre-contact catalyst detectors differ between paths (must be 0):', bad_frame)
need = [j for j in range(n) if F.qt[j] or F.decs[j]]
print('faults that touch Q or a decoder:', len(need), ' of which touch Q:', sum(F.qt[j] for j in need))
# rejection horizon of each fault: max over paths of the rejection tick (INF if some path is accepted)
R = {j: max(p['rej'] for p in F.paths[j]) for j in need}
# inverted index of cancellations: (det, value needed in e1's path to be cancelled) -> list of e2
canc = collections.defaultdict(list)
for j in need:
    for d, v in fr[j].items():
        canc[(d, (-v) % P.det_mod[d])].append(j)
needset = set(need)
order = sorted(need, key=lambda j: (F.order[j], j))
pos = {j: i for i, j in enumerate(order)}
pairs = []
cnt = collections.Counter()
qarr = [qeff[j] for j in order]
for i1, j1 in enumerate(order):
    R1 = R[j1]
    later = order[i1 + 1:]
    if R1 >= INF:
        sel = set(later)
        cnt['e1 accepted in some path'] += len(sel)
    else:
        sel = set(j2 for j2 in later if qeff[j2] <= R1)
        cnt['q2 before rejection horizon'] += len(sel)
        # cancellers: e2 whose frame flips cancel a fired detector of some path of e1 (before e2's contact)
        extra = set()
        for p in F.paths[j1]:
            for d, v in p['dv'].items():
                for j2 in canc.get((d, v), ()):
                    if pos[j2] > i1 and j2 not in sel and P.det_tick[d] < qeff[j2]:
                        extra.add(j2)
        cnt['cancelling frame flips'] += len(extra)
        sel |= extra
    # both must touch Q, or share a decoder (QF x QF and QF x QT pairs without a shared decoder are exact in Python)
    for j2 in sel:
        if (F.qt[j1] and F.qt[j2]) or (F.decs[j1] & F.decs[j2]):
            cnt['engine pairs'] += 1
            if STORE:
                pairs.append((j1, j2))
print(dict(cnt), '%.0fs' % (time.time() - t0), flush=True)
json.dump(dict(summary=dict(cnt), qeff=qeff, pairs=pairs), open(stem + '.cands.json', 'w'))
