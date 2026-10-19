"""Write the standard set of protocols to protocols/out/ (agent G1):
baselines of sets 1-3 and the main redesigns, at p in {5e-4, 1e-3, 2e-3}, SD6 and SI1000.

    python3 protocols/make_all.py [--p 5e-4,1e-3,2e-3] [--noise SD6,SI1000] [--only name]
File names: set<k>_<variant>_<noise>_<p>.pir (+ .meta.json, .outer.json, .catalyst.json, .protocol.json, luts).
"""
import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
sys.path.insert(0, ROOT)
from protocols.build import build_protocol  # noqa: E402

STANDARD = [(1, 'baseline'), (2, 'baseline'), (3, 'baseline'),
            (3, 'set3_strict_lean'), (3, 'set3_strict_lean53'), (3, 'set3_jit_qsurf53_unfan'),
            (3, 'set3_jit_golay'), (2, 'set2_jit_qsurf73'), (2, 'set2_jit_qr19')]


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument('--p', default='5e-4,1e-3,2e-3')
    ap.add_argument('--noise', default='SD6,SI1000')
    ap.add_argument('--only', default=None)
    ap.add_argument('--out', default=os.path.join(HERE, 'out'))
    a = ap.parse_args(argv)
    index = []
    for s, v in STANDARD:
        if a.only and a.only not in v:
            continue
        for noise in a.noise.split(','):
            for p in [float(x) for x in a.p.split(',')]:
                name = 'set%d_%s_%s_%g' % (s, v, noise, p)
                path = os.path.join(a.out, name + '.pir')
                c, meta = build_protocol(s, v, noise, p, path=path)
                w = meta['written']
                index.append(dict(name=name, set=s, variant=v, noise=noise, p=p, path=path, **{
                    k: w[k] for k in ('ntick', 'nloc', 'peak_qubits', 'peak_qutrits', 'qudit_ticks')}))
                print(name, w['ntick'], w['nloc'], flush=True)
    json.dump(index, open(os.path.join(a.out, 'index.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
