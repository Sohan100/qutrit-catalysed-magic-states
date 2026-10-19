"""Memory test of a catalyst on agent E's engine (direct sampling): prepare, R rounds, final check.

    python3 gadgets/engine_memory.py KIND p R shots [model] [ctick] [mode]

Z-type failure = lambda != 1 after Catalyst.decode_final on the engine's final record string ('fin').
X-type logical errors are invisible to the final TMX check (|omega>_L is an X_L eigenstate), so the engine
measures eps_Z only; G2's frame simulator (test_catalyst.py memory) measures both.
"""
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
sys.path.insert(0, HERE)
from test_catalyst import build  # noqa: E402

ENGINE = os.path.join(ROOT, 'engine', 'protosim')


def run(kind, p, R, shots, model='SD6', ctick=False, mode='correct', seed=1, maxsec=900):
    prog, cat, marks = build(kind, mode, R=R, model=model, p=p, backend='E', correction_tick=ctick)
    out = prog.path[:-4] + '.shots.jsonl'
    t0 = time.time()
    r = subprocess.run([ENGINE, prog.path, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'out=%s' % out,
                        'maxsec=%d' % maxsec], capture_output=True, text=True)
    agg = r.stdout.strip().splitlines()[-1] if r.stdout.strip() else r.stderr
    n = 0
    status = {}
    fins, accs, psacc = [], [], []
    ps_ids = set(d['id'] for d in prog.dets if 'PS' in d['tags'])
    with open(out) as f:
        for line in f:
            d = json.loads(line)
            n += 1
            status[d['st']] = status.get(d['st'], 0) + 1
            if 'fin' in d:
                fins.append([int(ch) for ch in d['fin']])
                accs.append(d['st'] == 'accepted')
                psacc.append(not any(i in ps_ids for i in d['det']))
    import numpy as np
    lam, s0 = cat.decode_final(np.array(fins, dtype=np.int64)) if fins else (np.zeros(0), np.zeros(0))
    bad = np.asarray(lam) != 1
    accs = np.array(accs, dtype=bool)
    fz, nacc, fza = int(bad.sum()), int(accs.sum()), int((bad & accs).sum())
    psacc = np.array(psacc, dtype=bool)
    nps, fzps = int(psacc.sum()), int((bad & psacc).sum())
    os.remove(out)
    return dict(kind=kind, p=p, R=R, model=model, mode=mode, correction_tick=ctick, shots=n, fail_Z=fz,
                strict_accepted=nacc, fail_Z_strict=fza, accepted=nps, fail_Z_acc=fzps, status=status, seconds=time.time() - t0, engine=agg[:300])


if __name__ == '__main__':
    kind, p, R, shots = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    model = sys.argv[5] if len(sys.argv) > 5 else 'SD6'
    ctick = len(sys.argv) > 6 and sys.argv[6] == '1'
    mode = sys.argv[7] if len(sys.argv) > 7 else 'correct'
    seed0 = int(os.environ.get('G2_SEED', '0'))
    res = run(kind, p, R, shots, model, ctick, mode, seed=R * 13 + 7 + 1000 * seed0)
    res['seed0'] = seed0
    print(json.dumps(res))
    with open(os.path.join(HERE, 'results', 'memory_engine.jsonl'), 'a') as f:
        f.write(json.dumps(res) + '\n')
