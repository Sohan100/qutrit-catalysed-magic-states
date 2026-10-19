"""Memory runs with G2's frame simulator: prepare, R rounds, final check. Appends JSON lines to results/memory_g2sim.jsonl.

    python3 run_memory.py KIND p R1,R2 shots1,shots2 [ctick] [mode]
"""
import json
import os
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from test_catalyst import test_memory  # noqa: E402

kind, p = sys.argv[1], float(sys.argv[2])
Rs = [int(v) for v in sys.argv[3].split(',')]
shots = [int(v) for v in sys.argv[4].split(',')]
ctick = len(sys.argv) > 5 and sys.argv[5] == '1'
mode = sys.argv[6] if len(sys.argv) > 6 else 'correct'
backend = os.environ.get('G2_BACKEND', 'mock')
model = os.environ.get('G2_MODEL', 'SD6')
seed0 = int(os.environ.get('G2_SEED', '0'))
for R, S in zip(Rs, shots):
    t0 = time.time()
    r = test_memory(kind, p, [R], S, ctick=ctick, mode=mode, seed=R * 7 + 1 + 1000 * seed0, maxsec=1500,
                    backend=backend, model=model)
    row = dict(kind=kind, p=p, R=R, correction_tick=ctick, mode=mode, noise=model, sim='g2sim', backend=backend,
               seed0=seed0, merge_1q=os.environ.get('G2_MERGE', '0') == '1', **r[R])
    with open(os.path.join(HERE, 'results', 'memory_g2sim.jsonl'), 'a') as f:
        f.write(json.dumps(row) + '\n')
