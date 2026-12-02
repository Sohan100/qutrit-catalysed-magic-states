"""CPU cost per shot of the pass72b production, from the files the chunks wrote: engine attempts per second
(.engine.json), GARI-NMS-8 ms per accepted shot (.dec.npz t_gari, both runs), first stage and stage 1b s per
accepted shot (.stage1.npz and .stage1b.npz cpu), Tesseract forced gap s per flagged shot (.gap.npz cpu).

    python cost72b.py
"""
import glob
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
D = os.path.normpath(os.path.join(HERE, '..', 'out', 'prod'))
POINTS = [('SD6', '0.0005'), ('SD6', '0.001'), ('SI1000', '0.0005'), ('SI1000', '0.001')]


def main():
    print('| point | engine, attempts per s | GARI-NMS-8, ms per accepted shot | stage 1, s per accepted shot | '
          'stage 1b, s per accepted shot | Tesseract, s per flagged shot | chain, s per accepted shot |')
    print('|---|---|---|---|---|---|---|')
    out = {}
    for noise, p in POINTS:
        sh = sec = tg = acc = c1 = c1b = n1b = cg = ng = 0.0
        for f in sorted(glob.glob(os.path.join(D, 'p72b.%s.%s.s*.dec.npz' % (noise, p)))):
            st = f[:-8]
            e = json.load(open(st + '.engine.json'))['agg']
            sh += e['shots']
            sec += e['seconds']
            z = np.load(f)
            tg += float(z['t_gari'])
            acc += len(z['F'])
            if os.path.exists(st + '.stage1.npz'):
                c1 += float(np.nansum(np.load(st + '.stage1.npz')['cpu']))
            if os.path.exists(st + '.stage1b.npz'):
                b = np.load(st + '.stage1b.npz')
                c1b += float(np.nansum(b['cpu']))
                n1b += len(b['cpu'])
            for g in (st + '.gap.npz', st + '.gapb.npz'):
                if os.path.exists(g):
                    gz = np.load(g)
                    cg += float(np.nansum(gz['cpu']))
                    ng += len(gz['rows'])
        if not acc:
            continue
        r = dict(eng=sh / sec, gari=1e3 * tg / acc, s1=c1 / acc, s1b=c1b / max(1, n1b), tess=cg / max(1, ng))
        r['chain'] = (sec / sh) * (sh / acc) + tg / acc + c1 / acc + r['s1b'] + cg / acc
        out['%s %s' % (noise, p)] = r
        print('| %s $%s$ | %.0f | %.0f | %.2f | %.2f | %.1f | %.2f |' % (
            noise, p, r['eng'], r['gari'], r['s1'], r['s1b'], r['tess'], r['chain']))
    json.dump(out, open(os.path.join(D, 'cost.json'), 'w'), indent=1)


if __name__ == '__main__':
    main()
