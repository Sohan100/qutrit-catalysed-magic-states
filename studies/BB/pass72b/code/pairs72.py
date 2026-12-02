"""Pairs of faults around the column (a check of d_eff beyond single faults). pass72b copy: catalyst size from the
catalyst side file, distinct failing pairs counted (not only shots), WINDOW=0 skips the window test (classes72b.py
runs it with scores), and the forced gap of every wrong shot.

Two tests on the zero-rate twin of a PIR (force72.py), decoded with the catalyst rule and joint GARI-NMS-8:

  window  every catalyst data qutrit j, both gates, every window of k = 1..6 consecutive layers: a catalyst Pauli
          E in {X, Z, XZ} on j in the idle tick before its CC of the first layer of the window (or, for the first
          layer of a gate, the last idle tick before it) and E^-1 in the HDEP2 location of its CC of the last
          layer.  This is the half-cancel class: with a catalyst check after every layer it needs a flag of a
          persistent error to be hidden whenever the window spans two layers or more.
  random  uniform random pairs of main-circuit fault (location, Pauli) whose location acts on a column qubit, a
          copy qubit or a catalyst data qutrit (`n` pairs, numpy seed `seed`).

A pair fails if its shot passes the catalyst rule and lambda and the decoded output has 1 - F > 1e-6 (the loosest
cut; any score cut only removes shots).  Each pair runs `shots` times with different random ideal outcomes.

    python pairs72.py <pir> <q> <out.json> [n_random] [seed] [shots]
"""
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from force72 import Forcer, NOISE, PAIR, ENGINE  # noqa: E402
from post.decoders import fidelity  # noqa: E402


def noise_pauli(op, k):
    q = k + 1
    if op == 'QDEP1':
        return [q & 1, q >> 1]
    if op == 'QDEP2':
        return [q & 1, (q >> 1) & 1, (q >> 2) & 1, (q >> 3) & 1]
    if op == 'QXERR':
        return [1, 0]
    if op == 'QZERR':
        return [0, 1]
    if op == 'TDEP1':
        return [q % 3, q // 3]
    if op == 'TDEP2':
        return [q % 3, (q // 3) % 3, (q // 9) % 3, (q // 27) % 3]
    if op == 'TXERR':
        return [1 + k, 0]
    if op == 'TZERR':
        return [0, 1 + k]
    if op == 'HDEP2':
        return [(q % 4) & 1, (q % 4) >> 1, (q // 4) % 3, (q // 4) // 3]
    raise KeyError(op)


NPAULI = dict(QDEP1=3, QDEP2=15, QXERR=1, QZERR=1, TDEP1=8, TDEP2=80, TXERR=2, TZERR=2, HDEP2=35)


def run_lists(Fo, lists, shots, seed, tag):
    """Run fault lists [(loc, paulis), ...] (flat locations) on the zero twin, `shots` shots each."""
    ff = os.path.join(Fo.wd, tag + '.multi')
    with open(ff, 'w') as fh:
        for j, fl in enumerate(lists):
            if j:
                fh.write('%\n')
            for loc, pa in fl:
                fh.write('@%d %s\n' % (loc, ' '.join(str(x) for x in pa)))
    out = os.path.join(Fo.wd, tag + '.jsonl')
    r = subprocess.run([ENGINE, Fo.zpir, 'direct', 'shots=%d' % (len(lists) * shots), 'seed=%d' % seed, 'abort=1',
                        'forcemulti=' + ff, 'per=%d' % shots, 'out=' + out], capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    rows = [json.loads(l) for l in open(out)]
    os.remove(out)
    sh = Fo.R.load(rows)
    pair_of = sh['s'] // shots
    res = dict(lists=len(lists), shots=len(lists) * shots, rows=len(rows), ok=int(sh['ok'].sum()), wrong=0, bad=[])
    idx = np.flatnonzero(sh['ok'])
    if len(idx):
        syn = Fo.M.syndromes(sh['D'][idx])
        a0, b0 = Fo.M.frame_obs(sh['fx'][idx], sh['fz'][idx])
        g = Fo.G.decode(syn)
        F = fidelity(sh['psi'][idx], a0 ^ g['pred'][:, 0], b0 ^ g['pred'][:, 1])
        bad = 1 - F > 1e-6
        res['wrong'] = int(bad.sum())
        res['bad'] = [dict(pair=int(pair_of[i]), F=float(f), faults=lists[int(pair_of[i])]) for i, f in
                      zip(idx[bad], F[bad])][:50]
        res['pairs_accepted'] = int(len(np.unique(pair_of[idx])))
        res['pairs_wrong'] = int(len(np.unique(pair_of[idx[bad]])))
        if bad.any() and os.environ.get('PAIRGAP', '1') == '1':
            gg = Fo.gap(syn[bad], g['pred'][bad])
            for d_, x in zip(res['bad'], gg):
                d_['gap_dB'] = round(float(x), 1)
            res['wrong_gaps_dB'] = sorted(round(float(x), 1) for x in gg)
    return res


def main():
    pir, q, out = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    n_random = int(sys.argv[4]) if len(sys.argv) > 4 else 20000
    seed = int(sys.argv[5]) if len(sys.argv) > 5 else 1
    shots = int(sys.argv[6]) if len(sys.argv) > 6 else 2
    Fo = Forcer(pir, q, workdir=os.path.join(os.path.dirname(os.path.abspath(out)), 'pairs_tmp_' + os.path.basename(pir)[:-4]))
    # flat location table of the main circuit: (flat loc, op, tick, qudits of that location)
    locs = []
    flat = 0
    blk = False
    for i, L in enumerate(Fo.lines):
        s = L.split()
        if not s:
            continue
        if s[0] == 'OFFLINE_BEGIN':
            blk = True
        elif s[0] == 'OFFLINE_END':
            blk = False
        if s[0] in NOISE:
            tg = [int(x) for x in s[2:]]
            groups = [tg[k:k + 2] for k in range(0, len(tg), 2)] if s[0] in PAIR else [[x] for x in tg]
            for g_ in groups:
                if not blk:
                    locs.append((flat, s[0], Fo.tick_of[i], g_))
                flat += 1
    outer = json.load(open(pir[:-4] + '.outer.json'))
    col = set(outer['data_ids'][c] for c in outer['column'])
    names = json.load(open(pir[:-4] + '.meta.json'))['qubit_names']
    copies = set(i for i, nm in enumerate(names) if '_c' in nm and (nm.startswith('p') or nm.startswith('j')))
    cj = json.load(open(pir[:-4] + '.catalyst.json'))
    n2 = int((cj[0] if isinstance(cj, list) else cj)['n'])
    catd = set(range(n2))
    res = dict(pir=os.path.basename(pir), q=q, copies=len(copies))

    def touches(op, g_):
        if op in ('TDEP1', 'TXERR', 'TZERR'):
            return g_[0] in catd
        if op == 'TDEP2':
            return g_[0] in catd or g_[1] in catd
        if op == 'HDEP2':
            return g_[0] in col or g_[0] in copies or g_[1] in catd
        return any(x in col or x in copies for x in g_)
    near = [(fl, op) for fl, op, t, g_ in locs if touches(op, g_)]
    res['near_locations'] = len(near)
    # window test
    lists, desc = [], []
    for j in (range(n2) if os.environ.get('WINDOW', '1') == '1' else []):
        cc = Fo.cc_ticks(j)
        ticks = [t for t, r, c in cc]
        for gate in (0, 1):
            nl_ = len(ticks) // 2
            gt = ticks[nl_ * gate:nl_ * gate + nl_]
            for a in range(nl_):
                for b in range(a, nl_):
                    # E before the CC of layer a: the last idle (TDEP1) location of j before that tick
                    before = None
                    for t in range(gt[a] - 1, gt[a] - 12, -1):
                        L = Fo.noise_lines('TDEP1', t, j)
                        if L:
                            before = (L[0][0], L[0][1])
                            break
                    hd = Fo.noise_lines('HDEP2', gt[b], j)
                    if before is None or not hd:
                        continue
                    for ex, ez in ((1, 0), (0, 1), (1, 1)):
                        nl, pos = before
                        lists.append([(Fo_flat(Fo, nl, pos), [ex, ez]),
                                      (Fo_flat(Fo, hd[0][0], hd[0][1]), [0, 0, (3 - ex) % 3, (3 - ez) % 3])])
                        desc.append((j, gate, a, b, ex, ez))
    r1 = run_lists(Fo, lists, shots, seed, 'window') if lists else dict(lists=0, bad=[])
    for bb in r1['bad']:
        bb['desc'] = desc[bb['pair']]
    res['window'] = r1
    print('window test', json.dumps({k: v for k, v in r1.items() if k != 'bad'}), flush=True)
    # random pairs
    rng = np.random.default_rng(seed)
    lists = []
    for _ in range(n_random):
        i1, i2 = rng.choice(len(near), 2, replace=False)
        pr = []
        for ii in (i1, i2):
            fl, op = near[ii]
            k = int(rng.integers(NPAULI[op]))
            pr.append((fl, noise_pauli(op, k)))
        lists.append(pr)
    r2 = run_lists(Fo, lists, shots, seed + 1, 'random')
    res['random'] = r2
    print('random pairs', json.dumps({k: v for k, v in r2.items() if k != 'bad'}), flush=True)
    json.dump(res, open(out, 'w'), indent=1)


def Fo_flat(Fo, nl, pos):
    """flat location of position `pos` of noise line ordinal `nl`."""
    if not hasattr(Fo, '_nl_flat'):
        starts = []
        flat = 0
        for L in Fo.lines:
            s = L.split()
            if s and s[0] in NOISE:
                starts.append(flat)
                n = len(s) - 2
                flat += n // 2 if s[0] in PAIR else n
        Fo._nl_flat = starts
    return Fo._nl_flat[nl] + pos


if __name__ == '__main__':
    main()
