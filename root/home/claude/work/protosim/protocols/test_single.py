"""Single-fault sweep in strict mode (agent G1, spec deliverable 5): every noise location times every Pauli of its
channel, one fault per shot, `samples` shots each (random ideal outcomes redrawn).  A fault is "bad" if some sample
ends accepted under strict post-selection (no PS detector fired, final catalyst syndrome zero, lambda = 1) with
F < 1 - 1e-9.  Requires a protocol without OFFLINE blocks (qsurf catalysts).

    python3 protocols/test_single.py [preset_or_json ...] [--samples 2] [--noise SD6]
Writes protocols/tests_out/single_<name>_<noise>.json (summary) and .bad.jsonl (the bad faults, if any).
"""
import argparse
import json
import os
import subprocess
import sys
import time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
sys.path.insert(0, ROOT)
from protocols.build import build_protocol, PRESETS  # noqa: E402

ENGINE = os.path.join(ROOT, 'engine', 'protosim')
OUT = os.path.join(HERE, 'tests_out')

DEFAULT = ['set3_jit_qsurf53_unfan', 'set3_strict_lean']


def sweep(variant, noise='SD6', samples=2, p=1e-3, set_id=3, maxsec=3000):
    os.makedirs(OUT, exist_ok=True)
    name = variant if isinstance(variant, str) else 'custom'
    v = variant
    if isinstance(variant, str) and variant not in PRESETS and variant.startswith('{'):
        v = json.loads(variant)
        name = 'custom'
    path = os.path.join(OUT, 'single_%s_%s.pir' % (name, noise))
    c, meta = build_protocol(set_id, v, noise, p, path=path)
    bad = path[:-4] + '.bad.jsonl'
    t0 = time.time()
    r = subprocess.run([ENGINE, path, 'single', 'samples=%d' % samples, 'abort=1', 'seed=9', 'out=' + bad,
                        'maxsec=%d' % maxsec], capture_output=True, text=True)
    try:
        res = json.loads(r.stdout)
    except Exception:
        res = dict(error=(r.stdout + r.stderr)[-1000:])
    res.update(variant=v, noise=noise, p=p, nloc=meta['written']['nloc'], wall=time.time() - t0, pir=path)
    nbad = sum(1 for _ in open(bad)) if os.path.exists(bad) else -1
    res['bad_lines'] = nbad
    res['pass'] = (res.get('faults_bad', 1) == 0 and res.get('locations', 0) >= meta['written']['nloc'])
    json.dump(res, open(path[:-4] + '.json', 'w'), indent=1, default=str)
    return res


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('variants', nargs='*', default=DEFAULT)
    ap.add_argument('--samples', type=int, default=2)
    ap.add_argument('--noise', default='SD6')
    ap.add_argument('--set', type=int, default=3)
    a = ap.parse_args()
    for v in a.variants:
        res = sweep(v, a.noise, a.samples, set_id=a.set)
        print(json.dumps({k: res.get(k) for k in ('variant', 'noise', 'nloc', 'locations', 'faults', 'faults_bad',
                                                     'faults_always_accepted', 'faults_accepted_some', 'seconds',
                                                     'status_hist', 'pass', 'error')}), flush=True)
