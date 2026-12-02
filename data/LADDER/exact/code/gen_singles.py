"""LADDER exact: every single fault (location x Pauli of its channel) of a PIR as a multi-mode fault-list file.

    python3 gen_singles.py <pir> <lists out> <index out json>
index: list of [loc, p0, p1, p2, p3, r_f, op, tick, qudits]
"""
import json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pirmap import PirMap, NPAULI  # noqa: E402

pir, lo, io = sys.argv[1], sys.argv[2], sys.argv[3]
M = PirMap(pir)
idx = []
with open(lo, 'w') as f:
    first = True
    for L in M.locs:
        if L['rate'] <= 0:
            continue
        for p in M.paulis(L['op']):
            if not first:
                f.write('%\n')
            first = False
            f.write(M.fault_line(L['loc'], p) + '\n')
            idx.append([L['loc']] + list(p) + [L['rate'] / NPAULI[L['op']], L['op'], L['tick'], list(L['q'])])
json.dump(idx, open(io, 'w'))
print(len(idx), 'single faults')
