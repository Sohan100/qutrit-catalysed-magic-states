"""Protocol tests (agent G1, spec deliverable 5):
  (a) every variant builds and passes the engine's zero mode (F = 1, lambda = 1, all detectors 0),
  (b) a short direct run at p = 1e-3 completes for each set and noise model.
Writes protocols/tests_out/test_protocols.json and prints a table.
    python3 protocols/test_protocols.py [--zero-shots 30] [--direct-shots 200] [--only set3]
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

VARIANTS = [(1, 'baseline'), (2, 'baseline'), (3, 'baseline')] + \
    [(3, k) for k in PRESETS if k.startswith('set3')] + [(2, k) for k in PRESETS if k.startswith('set2')] + \
    [(3, {'outer_ec': 'zmid:2,zevery:2'}), (3, {'blocks': 'jit', 'catalyst': 'golay_steane', 'strip': 'unfan:defer'}),
     (3, {'control': 'seq:3', 'catalyst': 'qsurf:5:3', 'cat_mode': 'detect'}),
     (3, {'outer': 'surface:5x3', 'blocks': 'jit', 'catalyst': 'qsurf:5:3', 'cat_mode': 'detect', 'strip': 'unfan'})]


def vname(s, v):
    if isinstance(v, str):
        return 'set%d_%s' % (s, v)
    return 'set%d_custom_%s' % (s, '_'.join('%s-%s' % (k, str(x).replace(':', '').replace(',', '+'))
                                             for k, x in sorted(v.items())))


def run(zero_shots=30, direct_shots=200, only=None, noises=('SD6', 'SI1000'), p=1e-3):
    os.makedirs(OUT, exist_ok=True)
    rows = []
    for s, v in VARIANTS:
        name = vname(s, v)
        if only and only not in name:
            continue
        for noise in noises:
            path = os.path.join(OUT, '%s_%s_%g.pir' % (name, noise, p))
            row = dict(name=name, set=s, variant=v, noise=noise)
            t0 = time.time()
            try:
                c, meta = build_protocol(s, v, noise, p, path=path)
            except Exception as e:
                row['build_error'] = repr(e)
                rows.append(row)
                print(name, noise, 'BUILD ERROR', e, flush=True)
                continue
            row['build_sec'] = round(time.time() - t0, 2)
            row.update({k: meta['written'][k] for k in ('ntick', 'nloc', 'peak_qubits', 'peak_qutrits', 'qudit_ticks')})
            row['ndet'] = meta['ndet']
            z = subprocess.run([ENGINE, path, 'zero', 'shots=%d' % zero_shots, 'seed=2'], capture_output=True, text=True)
            try:
                zj = json.loads(z.stdout)
                row['zero'] = dict(violations=zj['violations'], min_F=zj['min_F'], examples=zj['examples'][:3],
                                   counts=zj['agg']['counts'])
            except Exception:
                row['zero'] = dict(error=(z.stdout + z.stderr)[-500:])
            if direct_shots:
                dd = subprocess.run([ENGINE, path, 'direct', 'shots=%d' % direct_shots, 'seed=3', 'maxsec=120'],
                                    capture_output=True, text=True)
                try:
                    dj = json.loads(dd.stdout)
                    ag = dj['agg']
                    row['direct'] = dict(shots=ag['shots'], counts=ag['counts'], shots_per_s=ag['shots_per_s'],
                                         mean_fired_locations=ag['nfired_total'] / max(ag['shots'], 1),
                                         offline_attempts=ag['offline_attempts'])
                except Exception:
                    row['direct'] = dict(error=(dd.stdout + dd.stderr)[-500:])
            rows.append(row)
            zz = row['zero']
            print('%-60s %-6s ticks %4d qubits %4d qutrits %4d zero viol %s minF %s direct %s' % (
                name, noise, row['ntick'], row['peak_qubits'], row['peak_qutrits'], zz.get('violations'),
                zz.get('min_F'), row.get('direct', {}).get('counts')), flush=True)
    json.dump(rows, open(os.path.join(OUT, 'test_protocols.json' if not only else 'test_protocols_%s.json' % only),
                         'w'), indent=1, default=str)
    bad = [r['name'] + '/' + r['noise'] for r in rows if 'build_error' in r or r.get('zero', {}).get('violations', 1)]
    print('FAILURES:', bad if bad else 'none')
    return rows


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--zero-shots', type=int, default=30)
    ap.add_argument('--direct-shots', type=int, default=200)
    ap.add_argument('--only', default=None)
    a = ap.parse_args()
    run(a.zero_shots, a.direct_shots, a.only)
