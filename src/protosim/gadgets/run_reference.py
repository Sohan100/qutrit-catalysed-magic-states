"""Reference memory numbers for the protocol builders (g2sim on the mock builder, SD6).

    python3 run_reference.py            appends to results/reference.jsonl, prints a markdown table

* correct mode with the correction tick (the protocol default): per-round eps_X, eps_Z from the slope
  between R = R1 and R2 (among shots that pass the qsurf preparation);
* detect mode: per-round acceptance a = (A(R2)/A(R1))^(1/(R2-R1)), preparation acceptance A(R1)/a^R1, and the
  post-selected per-round failure (slope among accepted shots).
"""
import json
import math
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from test_catalyst import test_memory  # noqa: E402
from summarize_memory import slope  # noqa: E402

JOBS = [
    # kind, p, R1, R2, shots1, shots2
    ('golay_steane', 1e-3, 5, 25, 60000, 40000),
    ('qr19_steane', 1e-3, 5, 25, 30000, 20000),
    ('colour7_steane', 1e-3, 5, 25, 30000, 20000),
    ('qsurf:3:3', 1e-3, 5, 25, 40000, 40000),
    ('qsurf:5:3', 1e-3, 5, 25, 40000, 40000),
    ('qsurf:7:3', 1e-3, 5, 25, 40000, 40000),
    ('qsurf:5:5', 1e-3, 5, 25, 40000, 40000),
]


def main():
    rows = []
    out = os.path.join(HERE, 'results', 'reference.jsonl')
    for kind, p, R1, R2, s1, s2 in JOBS:
        for mode in ('correct', 'detect'):
            t0 = time.time()
            r = test_memory(kind, p, [R1, R2], max(s1, s2), ctick=(mode == 'correct'), mode=mode, seed=11,
                            maxsec=400)
            a, b = r[R1], r[R2]
            row = dict(kind=kind, p=p, mode=mode, R1=R1, R2=R2, run1=a, run2=b, seconds=time.time() - t0)
            if mode == 'correct':
                sx = slope(a['accepted'], a['fail_X_acc'], R1, b['accepted'], b['fail_X_acc'], R2)
                sz = slope(a['accepted'], a['fail_Z_acc'], R1, b['accepted'], b['fail_Z_acc'], R2)
                row.update(eps_X=sx, eps_Z=sz, prep_acc=(a['accepted'] + b['accepted']) / (a['shots'] + b['shots']))
            else:
                A1, A2 = a['accepted'] / a['shots'], b['accepted'] / b['shots']
                acc_round = (A2 / A1) ** (1.0 / (R2 - R1)) if A1 > 0 and A2 > 0 else float('nan')
                row.update(acc_round=acc_round, acc_prep=A1 / acc_round ** R1 if acc_round == acc_round else None,
                           eps_Z_ps=slope(a['accepted'], a['fail_Z_acc'], R1, b['accepted'], b['fail_Z_acc'], R2),
                           eps_X_ps=slope(a['accepted'], a['fail_X_acc'], R1, b['accepted'], b['fail_X_acc'], R2))
            rows.append(row)
            with open(out, 'a') as f:
                f.write(json.dumps(row) + '\n')
            print(json.dumps({k: v for k, v in row.items() if k not in ('run1', 'run2')}), flush=True)


if __name__ == '__main__':
    main()
