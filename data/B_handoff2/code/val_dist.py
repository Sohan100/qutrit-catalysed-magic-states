"""Circuit-level distance of the joint decoding models (agent B_handoff2): the fewest mechanisms (unit weights) and the
lightest set (log-likelihood weights) with zero syndrome (lambda row included) and an odd observable, by integer
programming on the extended model of each sector and, for comparison, on the pass's own model.
    python3 val_dist.py <pir> <q>"""
import copy, os, sys, time
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import numpy as np
import hsim, jointdec


def minlog(hg, unit):
    g = copy.copy(hg)
    g._h = None; g.cache = {}
    if unit:
        g.w = np.ones(hg.ne)
    w, sup = g.best(np.zeros(hg.nd, dtype=np.uint8), 1)
    return w, sup


def main():
    pir = sys.argv[1]; q = float(sys.argv[2])
    base = os.environ.get('B_BASE', os.path.dirname(HERE))
    H = hsim.Handoff(pir, os.path.join(base, 'circ'), verbose=False)
    J = jointdec.JointModel(pir, H, q, os.path.join(base, 'tables'), verbose=False)
    for s in 'XZ':
        for name, hg in (('joint', J.hg[s]), ('pass', J.A.dec[s])):
            for unit in (True, False):
                t0 = time.time()
                w, sup = minlog(hg, unit)
                desc = []
                for j in (sup if sup is not None else []):
                    (dd, o), p = hg.mech[j]
                    desc.append('rows%s o%d w%.1f' % (list(dd), o, hg.w[j]))
                print('%s sector %s %s: min %s = %.2f (%d mechanisms, %.0fs): %s' % (
                    os.path.basename(pir), s, name, 'count' if unit else 'weight', w,
                    0 if sup is None else len(sup), time.time() - t0, '; '.join(desc)), flush=True)


if __name__ == '__main__':
    main()
