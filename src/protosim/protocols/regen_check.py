"""Regenerate protocol circuits and run the static and zero-noise checks (main session, after FINALX/HROT fixes).

For every variant: build SD6 and SI1000 at p, check that no BRANCHQ qubit is in an open outer X check at QLINK_FINAL
(SD6 file), that no BRANCHQ qubit is Hadamard-rotated there (SI1000 against its SD6 twin), and run the engine's zero
mode.  python3 protocols/regen_check.py [--p 1e-3] [--only substr] [--out protocols/check_out]
"""
import argparse
import json
import os
import subprocess
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.join(ROOT, 'validate'))
from protocols.build import build_protocol, PRESETS  # noqa: E402
import hcheck  # noqa: E402

ENGINE = os.path.join(ROOT, 'engine', 'protosim')

VARIANTS = [(1, 'baseline'), (2, 'baseline'), (3, 'baseline')] + \
    [(3, k) for k in PRESETS if k.startswith('set3')] + [(2, k) for k in PRESETS if k.startswith('set2')]


def check(set_id, variant, p, out, zero_shots=40):
    name = 'set%d_%s' % (set_id, variant)
    paths = {}
    for noise in ('SD6', 'SI1000'):
        path = os.path.join(out, '%s_%s_%g.pir' % (name, noise, p))
        build_protocol(set_id, variant, noise, p, path=path)
        paths[noise] = path
    row = dict(name=name)
    row['open_x_at_final'] = hcheck.open_xcheck_branch_qubits(paths['SD6'])
    row['rotated_at_final_SI1000'] = hcheck.rotated_branch_qubits(paths['SI1000'], paths['SD6'])
    for noise, path in paths.items():
        z = subprocess.run(['nice', '-n', '10', ENGINE, path, 'zero', 'shots=%d' % zero_shots, 'seed=7'],
                           capture_output=True, text=True)
        try:
            zj = json.loads(z.stdout)
            row['zero_' + noise] = dict(violations=zj['violations'], min_F=zj['min_F'])
        except Exception:
            row['zero_' + noise] = dict(error=(z.stdout + z.stderr)[-400:])
    ok = (not row['open_x_at_final'] and not row['rotated_at_final_SI1000'] and
          all(row['zero_' + n].get('violations') == 0 and row['zero_' + n].get('min_F', 0) > 1 - 1e-9
              for n in ('SD6', 'SI1000')))
    row['ok'] = ok
    return row


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--p', type=float, default=1e-3)
    ap.add_argument('--only', default=None)
    ap.add_argument('--out', default=os.path.join(HERE, 'check_out'))
    a = ap.parse_args()
    os.makedirs(a.out, exist_ok=True)
    rows = []
    for s, v in VARIANTS:
        if a.only and a.only not in ('set%d_%s' % (s, v)):
            continue
        r = check(s, v, a.p, a.out)
        rows.append(r)
        print(json.dumps(r), flush=True)
    json.dump(rows, open(os.path.join(a.out, 'regen_check.json'), 'w'), indent=1)
    print('ALL OK' if all(r['ok'] for r in rows) else 'SOME FAILED')
