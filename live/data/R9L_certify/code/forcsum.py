# Forced-chunk summary (agent R9L_certify): per forced chunk (fchunk.py forced mode) the mixture, the shot count and
# every catalyst-accepted row that fails in the pass or end to end at D = 11 or 15, with its R7H class, pass est,
# pass infidelity, weight and end-to-end outcome and key.  Small json, so that only summaries travel.
#   python3 forcsum.py <out json> <prefix glob> [...]
import sys, os, json, glob
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from e2e_lowp import zm
FAIL = 1e-6
ORDER = ('X', 'XA', 'P', 'S', 'H2', 'H', 'HX', 'T')
CNT = {'X': 'NX', 'XA': 'NXA', 'P': 'NP', 'S': 'NS', 'H2': 'NH2', 'H': 'NH', 'HX': 'NHX', 'T': 'NT'}


def main():
    outp = sys.argv[1]
    pres = sorted(set(f[:-len('.w.npz')] for g in sys.argv[2:] for f in glob.glob(g + '.w.npz')))
    res = {}
    for pre in pres:
        gen = json.load(open(pre + '.gen.json'))
        if gen.get('beta') == 'natural':
            continue
        Ds = [D for D in (11, 15) if os.path.exists('%s.g%d.npz' % (pre, D))]
        N = int(json.load(open(pre + '.engine.json'))['agg']['shots'])
        w = np.load(pre + '.w.npz')
        cl = np.full(len(w['s']), 'none', dtype=object); done = np.zeros(len(w['s']), bool)
        for k in ORDER:
            m = (w[CNT[k]] > 0) & ~done; cl[m] = k; done |= m
        bp = 1 - w['F']
        e2e = {}
        anyf = bp > FAIL
        for D in Ds:
            g = np.load('%s.g%d.npz' % (pre, D))
            assert np.array_equal(w['s'], g['s'])
            gZm, FZm = zm(g)
            e2e[D] = (1 - FZm, np.minimum(g['gX'], gZm), g['gX'], gZm)
            anyf |= (1 - FZm) > FAIL
        rows = []
        for j in np.flatnonzero(anyf):
            r = dict(s=int(w['s'][j]), cls=str(cl[j]), est=float(w['est'][j]), bp=float(bp[j]), w=float(w['w'][j]),
                     NQ4=int(w['NQ4'][j]) if 'NQ4' in w.files else 0)
            for D in Ds:
                be, key, gX, gZm = e2e[D]
                r['be%d' % D] = float(be[j]); r['key%d' % D] = float(key[j])
                r['gX%d' % D] = float(gX[j]); r['gZm%d' % D] = float(gZm[j])
            rows.append(r)
        # accepted rows with a catalyst core at est <= 1e-8 (for the step-1 statistics)
        core = np.isin(cl, list(ORDER))
        res[os.path.basename(pre)] = dict(beta=gen['beta'], R=gen['R'], N=N, acc=int(len(w['s'])), Ds=Ds,
                                          core_acc=int(core.sum()), core_acc_e8=int((core & (w['est'] <= 1e-8)).sum()),
                                          rows=rows)
        print(os.path.basename(pre), N, len(w['s']), len(rows), flush=True)
    json.dump(res, open(outp, 'w'))


if __name__ == '__main__':
    main()
