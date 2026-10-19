"""Resource table of every protocol in protocols/tests_out (markdown), agent G1.

    python3 protocols/resources.py [--noise SD6]

Columns: peak live qubits, allocated qubits, peak live qutrits on the main clock, allocated qutrits (catalyst data,
check ancillas, Steane A/B blocks and factory qutrits), compiled ticks, qubit-ticks and qutrit-ticks of one full
attempt (live counts summed over compiled ticks, factories excluded), noise locations.
"""
import argparse
import glob
import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, 'tests_out')


def table(noise='SD6', pattern='*_%s_0.001.meta.json'):
    rows = []
    for path in sorted(glob.glob(os.path.join(OUT, pattern % noise))):
        m = json.load(open(path))
        proto = m.get('meta', {}).get('protocol')
        if not proto:
            continue
        name = os.path.basename(path)[:-len('_%s_0.001.meta.json' % noise)]
        if name.startswith('single_'):
            continue
        lc = m['live_counts']
        res = proto['catalyst'].get('resources', {})
        rows.append(dict(
            name=name, set=proto['set'], catalyst=proto['catalyst']['kind'], outer=proto['outer']['name'],
            qubits_peak=max(x[0] for x in lc), qubits_alloc=m['nqubits'],
            qutrits_peak=max(x[1] for x in lc), qutrits_alloc=m['nqutrits'],
            ticks=m['ntick'], qubit_ticks=sum(x[0] for x in lc), qutrit_ticks=sum(x[1] for x in lc), nloc=m['nloc'],
            factory=bool(res.get('factory_qutrits_each'))))
    return rows


def markdown(rows, noise):
    out = ['| protocol | outer | catalyst | qubits peak / alloc | qutrits peak / alloc | ticks | qubit-ticks | '
           'qutrit-ticks | locations (%s) |' % noise, '|---|---|---|---|---|---|---|---|---|']
    for r in rows:
        out.append('| %s | %s | %s | %d / %d | %d / %d%s | %d | %d | %d | %d |' % (
            r['name'], r['outer'], r['catalyst'], r['qubits_peak'], r['qubits_alloc'], r['qutrits_peak'],
            r['qutrits_alloc'], ' (f)' if r['factory'] else '', r['ticks'], r['qubit_ticks'], r['qutrit_ticks'],
            r['nloc']))
    return '\n'.join(out)


if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('--noise', default='SD6')
    a = ap.parse_args()
    rows = table(a.noise)
    print(markdown(rows, a.noise))
    json.dump(rows, open(os.path.join(OUT, 'resources_%s.json' % a.noise), 'w'), indent=1)
