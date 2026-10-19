# Class of diagnosed growth failures (xdiag.py growth fault lists) under the chain-core families (agent R8G_growth):
# maps every listed growth fault (noise instruction, qubit, Pauli) to its fault component, then counts the G3, G4, G5
# cores among them (N3, N4, N5) and lists the chain edges hit.
#   python3 xdcls.py <gfam npz> <xdiag summary json>
import sys, json, itertools
from collections import defaultdict
import numpy as np
GF = np.load(sys.argv[1]); X = json.load(open(sys.argv[2]))
L_inst, L_q1, L_q2, L_nc = GF['L_inst'], GF['L_q1'], GF['L_q2'], GF['L_nc']
cstart = np.concatenate([[0], np.cumsum(L_nc)[:-1]])
c_edge = GF['c_edge']; c_p1 = GF['c_p1']; c_p2 = GF['c_p2']
chain_edge = np.zeros(len(GF['E_u']), bool); chain_edge[np.unique(GF['chains'])] = True
cores = {k: set(tuple(int(x) for x in S) for S in GF['cores%d' % k]) for k in (3, 4, 5)}
PC = {'X': 1, 'Y': 2, 'Z': 3}
loc_of = {}
for l in range(len(L_inst)):
    loc_of[(int(L_inst[l]), int(L_q1[l]))] = (l, 0)
    if L_q2[l] >= 0:
        loc_of[(int(L_inst[l]), int(L_q2[l]))] = (l, 1)
for r in X:
    acc = defaultdict(lambda: [0, 0])
    for j, q, pa in r['gf']:
        l, side = loc_of[(j, q)]
        acc[l][side] = PC[pa]
    edges = []
    for l, (a, b) in acc.items():
        s = int(cstart[l])
        comps = range(s, s + int(L_nc[l]))
        cid = [c for c in comps if c_p1[c] == a and c_p2[c] == b]
        assert len(cid) == 1, (l, a, b)
        e = int(c_edge[cid[0]])
        if e >= 0 and chain_edge[e]:
            edges.append(e)
    cnt = defaultdict(int)
    for e in edges:
        cnt[e] += 1
    E = sorted(cnt)
    N = []
    for k in (3, 4, 5):
        N.append(sum(int(np.prod([cnt[x] for x in S])) for S in itertools.combinations(E, k) if S in cores[k]))
    print('seed %d i %5d gX %5.1f: %2d growth faults, %d on chain edges, N3 %d N4 %d N5 %d' % (
        r['seed'], r['i'], r['gX'], len(acc), len(edges), *N))
