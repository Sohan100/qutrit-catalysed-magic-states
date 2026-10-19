# Natural-row summary on the (pass est, growth key) grid (agent R9L_certify).  Runs where the chunks are (cloud or
# the laptop sandbox) and writes a small json, so that only grids travel between machines.
# Per natural chunk (fchunk.py natural mode: <pre>.engine.json, <pre>.gen.json, <pre>.w.npz, <pre>.g<D>.npz) and per
# cut (est <= e, key >= c), key = min(gX, gZM) as in R8G: rows n, decoder-estimate sum (0.75/(1+10^(gX/10)) +
# 1/(1+10^(gZM/10))), direct failures k (1 - F > 1e-6 with the ZM decision) and their infidelity sum.
#   python3 natgrid.py <out json> <D,D> <prefix glob> [...]
import sys, os, json, glob
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from e2e_lowp import zm
ECUTS = [1.0, 1e-6, 1e-7, 3e-8, 1e-8, 3e-9, 1e-9, 3e-10, 1e-10]
KCUTS = [0, 10, 20, 30, 40, 50, 60, 70, 80, 85, 90, 92, 94, 96, 98, 100, 102, 104, 106, 108, 110, 112, 113]
FAIL = 1e-6


def grid(pre, D):
    w = np.load(pre + '.w.npz'); g = np.load('%s.g%d.npz' % (pre, D))
    assert np.array_equal(w['s'], g['s'])
    gZm, FZm = zm(g)
    key = np.minimum(g['gX'], gZm)
    cal = lambda x: 1.0 / (1.0 + 10.0 ** (np.asarray(x, float) / 10.0))
    rest = 0.75 * cal(g['gX']) + cal(gZm)
    bad = 1 - FZm
    est = w['est']
    out = dict(n=[], rest=[], k=[], obs=[])
    for e in ECUTS:
        rn, rr, rk, ro = [], [], [], []
        for c in KCUTS:
            m = (est <= e) & (key >= c)
            f = m & (bad > FAIL)
            rn.append(int(m.sum())); rr.append(float(rest[m].sum())); rk.append(int(f.sum())); ro.append(float(bad[f].sum()))
        out['n'].append(rn); out['rest'].append(rr); out['k'].append(rk); out['obs'].append(ro)
    # failures (any key) for inspection
    fl = [dict(s=int(w['s'][j]), est=float(est[j]), key=float(key[j]), gX=float(g['gX'][j]), gZm=float(gZm[j]),
               bad=float(bad[j]), bad_pass=float(1 - w['F'][j])) for j in np.flatnonzero(bad > FAIL)]
    return out, fl


def main():
    outp, Ds = sys.argv[1], [int(x) for x in sys.argv[2].split(',')]
    pres = sorted(set(f[:-len('.w.npz')] for g in sys.argv[3:] for f in glob.glob(g + '.w.npz')))
    res = dict(ECUTS=ECUTS, KCUTS=KCUTS, chunks={})
    for pre in pres:
        gen = json.load(open(pre + '.gen.json'))
        if gen.get('beta') != 'natural':
            continue
        if not all(os.path.exists('%s.g%d.npz' % (pre, D)) for D in Ds):
            continue
        Natt = int(json.load(open(pre + '.engine.json'))['agg']['shots'])
        ch = dict(Natt=Natt, D={})
        for D in Ds:
            gr, fl = grid(pre, D)
            ch['D'][str(D)] = dict(grid=gr, fails=fl)
        res['chunks'][os.path.basename(pre)] = ch
        print(os.path.basename(pre), Natt, flush=True)
    json.dump(res, open(outp, 'w'))


if __name__ == '__main__':
    main()
