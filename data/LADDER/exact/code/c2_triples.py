"""LADDER exact: candidate class-2 triples (stuck control, flag silencer, X-type completion) for the engine.

  stuck control: a fault whose only Q contact is C-hat on part of a layer (cpart), first contact in [t_lo, t_hi]
  silencer:      a Q-free fault whose frame flips a record of a copy flag that the stuck control fires in all paths
  completion:    a fault that touches Q only through an X-type catalyst Pauli, first contact within `span` ticks after
                 the stuck control's contact

    python3 c2_triples.py <pir> <cands3 json (qtype)> <out json> <t_lo> <t_hi> <span> <jsonl> [<jsonl> ...]
"""
import collections, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pircat import PirCat  # noqa: E402

pir, c3p, outp = sys.argv[1:4]
t_lo, t_hi, span = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
shots = sys.argv[7:]
P = PirCat(pir)
qtype = json.load(open(c3p))['qtype']
flag = set(d for d in P.det_tags if 'FLAG' in P.det_tags[d])
rec_dets = collections.defaultdict(set)
for d, terms in P.det_terms.items():
    for c, r in terms:
        rec_dets[r].add(d)
first, flags_all, touch, xtype = {}, {}, collections.defaultdict(set), {}
for path in shots:
    for line in open(path):
        d = json.loads(line)
        j = d['j']
        fired = set(d['det'])
        flags_all[j] = (flags_all[j] & fired) if j in flags_all else (fired & flag)
        rf = d.get('rf', [])
        for r in rf[0::2]:
            for dd in rec_dets[r] & flag:
                touch[dd].add(j)
        if j in first:
            continue
        ft = d.get('ft', '').split()
        if not ft:
            first[j] = None
            continue
        first[j] = min(int(e[1:].split(':')[0]) if e[0] != 'R' else 10 ** 9 for e in ft)
        evs = [e for e in ft if e[0] in 'FP']
        if evs and not any(e[0] in 'CR' for e in ft):
            zpart = any((e[0] == 'F' and any(c != '0' for c in e[1:].split(':')[2])) or
                        (e[0] == 'P' and e[1:].split(':')[2][1] != '0') for e in evs)
            xtype[j] = not zpart
stuck = [j for j in first if first[j] is not None and qtype[j] == 'cpart' and t_lo <= first[j] <= t_hi and flags_all.get(j)]
comp = [j for j, x in xtype.items() if x]
print('stuck controls', len(stuck), 'X-type completions', len(comp))
sets = set()
for c in stuck:
    fl = flags_all[c]
    sil = None
    for dd in fl:
        s = set(h for h in touch[dd] if first.get(h) is None)
        sil = s if sil is None else sil & s
    for s_ in sorted(sil or ()):
        for x in comp:
            if first[c] <= first[x] <= first[c] + span:
                sets.add((c, s_, x))
print('candidate triples', len(sets))
json.dump(dict(sets=sorted(sets)), open(outp, 'w'))
