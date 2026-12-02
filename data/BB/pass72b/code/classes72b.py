"""Class checks of pass72b with forced faults on the zero-rate twin of a PIR (force72.Forcer), through the tl2s
catalyst rule, joint GARI-NMS-8 and the full Tesseract forced gap (the production score, gap72.py settings).

    python classes72b.py <pir> <q> <test> <shots> <seed> [options]

tests, as follows:
  bracket   every column r: the review's bracket faults X1 X2 (gate 1) and X3 X4 (gate 2) of brk.py, every subset of
            two, three and four of them, and the two-column set X1 X2 on r with X3 X4 on r+1.
  zl        a lightest Z_L of the catalyst on the idle locations right before gate 1 (both powers), alone, with the
            persisting X2 of column r, with the gate-2 bracket X3 X4 and with the gate-1 bracket X1 X2, every column.
  window    half-cancelled catalyst errors: every catalyst data qutrit, both gates, every window of consecutive
            layers a..b, E in {X, Z, XZ} on the qutrit at its last noise location before its CC of layer a (idle,
            cycle gate or the CC of layer a-1) and E^-1 in the CC noise of layer b (2 faults). With MASKS=1 the readouts inside the window that see the error are masked
            too, all but one per check (each mask a readout error of either power on that check's ancilla), which
            is the cheapest way through the tl2s rule (k - 2 masks per check for a window of k layers with a
            readout after every layer).
  stuck     stuck control on the group with the largest overlap with a lightest X_L: X on its control right after the
            fan-out and again right before the unfan (2 faults, the copy's flag stays silent), alone and with an
            X_L completion of either power on the rest of that X_L support right after the layer (2 + d_X - g_X).
Each line prints the faults, shots, rejections by reason, accepted, wrong (1 - F > 1e-6) and the forced gaps (dB) of
the wrong shots, and of all accepted shots for the bracket test.
"""
import itertools
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(HERE, 'review'))
from brk import Pir, fline  # noqa: E402
from force72 import Forcer  # noqa: E402


def tup(s):
    return tuple(int(x) for x in s.split())


def summary(name, nf, res, all_gaps=False):
    out = {k: res[k] for k in ('shots', 'rows', 'ps', 'catrule', 'lam', 'ok') if k in res}
    out['wrong'] = res.get('wrong', 0)
    F = res.get('F', [])
    g = res.get('gap_dB')
    if F:
        out['F_values'] = sorted(set(F))
    if g is not None:
        wg = [x for x, f in zip(g, F) if 1 - f > 1e-6]
        out['gap_wrong_dB'] = [min(wg), float(np.median(wg)), max(wg)] if wg else []
        if all_gaps:
            out['gap_all_dB'] = [min(g), float(np.median(g)), max(g)] if g else []
    print('%-46s faults %d %s' % (name, nf, json.dumps(out)), flush=True)
    return out


def catalyst(pir):
    cat = json.load(open(pir[:-4] + '.catalyst.json'))
    return cat[0] if isinstance(cat, list) else cat


def lightest(cat, which):
    H = np.array(cat['HX' if which == 'X' else 'HZ'], dtype=np.int64) % 3
    L = np.array(cat['xL' if which == 'X' else 'zL'], dtype=np.int64) % 3
    best, reps = None, []
    for c in itertools.product(range(3), repeat=H.shape[0]):
        v = (L + np.array(c) @ H) % 3
        w = int((v != 0).sum())
        if best is None or w < best:
            best, reps = w, []
        if w == best:
            reps.append(v.copy())
    return best, reps


def test_bracket(P, Fo, shots, seed, score):
    rs = sorted(P.branchq)
    res_all = []
    for r in rs:
        b1, b2 = P.bracket(r, 0), P.bracket(r, 1)
        X = {1: tup(fline(b1['Xb'])), 2: tup(fline(b1['Xa'])), 3: tup(fline(b2['Xb'])), 4: tup(fline(b2['Xa']))}
        print('column r=%d qubit %d: X1 tick %d, X2 tick %d, X3 tick %d, X4 tick %d' % (
            r, P.branchq[r], b1['Xb'][0], b1['Xa'][0], b2['Xb'][0], b2['Xa'][0]), flush=True)
        for n in (2, 3, 4):
            for S in itertools.combinations((1, 2, 3, 4), n):
                res = Fo.run([X[i] for i in S], shots=shots, seed=seed, tag='brk', score=score)
                res_all.append(dict(r=r, set=S, **summary('r=%d X%s' % (r, ''.join(str(i) for i in S)), n, res,
                                                          all_gaps=True)))
        r2 = rs[(rs.index(r) + 1) % len(rs)]
        c2 = P.bracket(r2, 1)
        fl = [X[1], X[2], tup(fline(c2['Xb'])), tup(fline(c2['Xa']))]
        res = Fo.run(fl, shots=shots, seed=seed, tag='brk', score=score)
        res_all.append(dict(r=r, r2=r2, set='X1X2 r, X3X4 r2', **summary('r=%d X1X2 + r=%d X3X4' % (r, r2), 4, res,
                                                                            all_gaps=True)))
    return res_all


def zl_faults(P, cat):
    """lightest Z_L on idle TDEP1 locations right before the first gate-1 CC of each support qutrit."""
    w, reps = lightest(cat, 'Z')
    v = reps[0]
    supp = [j for j in range(len(v)) if v[j]]
    tsum = {}
    tick = -1
    for L in P.lines:
        s = L.split()
        if not s:
            continue
        if s[0] == 'TICK':
            tick = int(L.split('#')[1].split()[0])
        elif s[0] in ('TSUM', 'TSUMI', 'TRX', 'TR', 'TX', 'TXI', 'TZ', 'TZI'):
            for x in s[1:]:
                tsum.setdefault(int(x), []).append(tick)
    T1 = min(min(P.cct[j]) for j in supp)
    zf = {1: [], 2: []}
    for j in supp:
        lastT = max(t for t in tsum.get(j, []) if t < T1)
        cand = [x for x in P.tlocs[j] if lastT <= x[0] < min(P.cct[j])]
        x = max(cand)
        for s in (1, 2):
            zf[s].append((x[2], x[3], 0, (s * int(v[j])) % 3))
    return w, supp, zf


def test_zl(P, Fo, shots, seed, score):
    cat = catalyst(P.path)
    w, supp, zf = zl_faults(P, cat)
    print('lightest Z_L weight %d on %s' % (w, supp), flush=True)
    out = []
    for r in sorted(P.branchq):
        b1, b2 = P.bracket(r, 0), P.bracket(r, 1)
        X1, X2, X3, X4 = (tup(fline(b['X' + s])) for b, s in ((b1, 'b'), (b1, 'a'), (b2, 'b'), (b2, 'a')))
        for s in (1, 2):
            sets = [('Z_L^%d' % s, zf[s]), ('Z_L^%d + X2 (persists)' % s, zf[s] + [X2]),
                    ('Z_L^%d + X3 X4 (gate-2 bracket)' % s, zf[s] + [X3, X4]),
                    ('Z_L^%d + X1 X2 (gate-1 bracket)' % s, zf[s] + [X1, X2])]
            if r != min(P.branchq):
                sets = sets[1:]
            for name, fl in sets:
                res = Fo.run(fl, shots=shots, seed=seed, tag='zl', score=score)
                out.append(dict(r=r, set=name, **summary('r=%d %s' % (r, name), len(fl), res)))
    return out


def tm_records(P, tn):
    """main ticks of catalyst-ancilla measurements: list of (tick, op, qutrit, check name)"""
    out = []
    tick = -1
    for L in P.lines:
        s = L.split()
        if not s:
            continue
        if s[0] == 'TICK':
            tick = int(L.split('#')[1].split()[0])
        elif s[0] in ('TM', 'TMX'):
            for x in s[1:]:
                nm = tn[int(x)]
                if nm.startswith('cat.a') or nm.startswith('cat.b'):
                    out.append((tick, s[0], int(x), nm[5:]))
    return out


def last_loc_before(Fo, j, T):
    """the last noise location acting on catalyst qutrit j before tick T (idle, cycle gate or the CC of the layer
    before), as a function (ex, ez) -> fault tuple with the qutrit Pauli X^ex Z^ez on j only"""
    for t in range(T - 1, T - 15, -1):
        for op in ('HDEP2', 'TDEP2', 'TDEP1'):
            L = Fo.noise_lines(op, t, j)
            if not L:
                continue
            x = L[0]
            if op == 'TDEP1':
                return lambda ex, ez, x=x: (x[0], x[1], ex, ez)
            if op == 'HDEP2':
                return lambda ex, ez, x=x: (x[0], x[1], 0, 0, ex, ez)
            if x[2] == j:
                return lambda ex, ez, x=x: (x[0], x[1], ex, ez, 0, 0)
            return lambda ex, ez, x=x: (x[0], x[1], 0, 0, ex, ez)
    return None


def test_window(P, Fo, shots, seed, score, masks=False):
    cat = catalyst(P.path)
    n2 = int(cat['n'])
    meta = json.load(open(P.path[:-4] + '.meta.json'))
    tn = meta['qutrit_names']
    checks = cat['geometry']['checks']
    # check index ci -> (type, support positions); ancilla names are '<a|b><type><ci>'
    tms = tm_records(P, tn)
    tot = dict(sets=0, accepted=0, wrong=0, gaps=[])
    res_lines = []
    for j in range(n2):
        cc = sorted(Fo.cc_ticks(j))
        ticks = [t for t, r, c in cc]
        nl = len(ticks) // 2
        for gate in (0, 1):
            gt = ticks[nl * gate:nl * gate + nl]
            for a in range(nl):
                for b in range(a, nl):
                    before = last_loc_before(Fo, j, gt[a])
                    hd = Fo.noise_lines('HDEP2', gt[b], j)
                    if before is None or not hd:
                        continue
                    for ex, ez in ((1, 0), (0, 1), (1, 1)):
                        fl = [before(ex, ez), (hd[0][0], hd[0][1], 0, 0, (3 - ex) % 3, (3 - ez) % 3)]
                        mask_sets = [[]]
                        if masks:
                            # checks that see E: Z checks for an X part, X checks for a Z part, holding qutrit j
                            seen = [ci for ci, ch in enumerate(checks) if j in ch['support'] and
                                    ((ch['type'] == 'Z' and ex) or (ch['type'] == 'X' and ez))]
                            per_check = []
                            for ci in seen:
                                ch = checks[ci]
                                rd = [(t, op, q) for (t, op, q, nm) in tms if nm == '%s%d' % (ch['type'], ci)
                                      and gt[a] < t < gt[b]]
                                per_check.append((ci, rd))
                            # MASKDROP=1: one mask fewer per check than the cheapest acceptance needs (a check of the
                            # lower bound: these sets should all be rejected)
                            keep_ = 2 if os.environ.get('MASKDROP') == '1' else 1
                            nmask = sum(max(0, len(rd) - keep_) for ci, rd in per_check)
                            if nmask == 0 or nmask > int(os.environ.get('MAXMASK', '3')):
                                continue
                            opts = []      # (noise line, position, 'X' or 'Z' readout error)
                            for ci, rd in per_check:
                                for (t, op, q) in rd[:max(0, len(rd) - keep_)]:
                                    kind = 'TXERR' if op == 'TM' else 'TZERR'
                                    L = Fo.noise_lines(kind, t, q)
                                    if L:
                                        opts.append((L[0][0], L[0][1], kind))
                            if len(opts) != nmask:
                                continue
                            mask_sets = []
                            for pw in itertools.product((1, 2), repeat=nmask):
                                mask_sets.append([(o[0], o[1], pw[i], 0) if o[2] == 'TXERR' else (o[0], o[1], 0, pw[i])
                                                  for i, o in enumerate(opts)])
                        for ms in mask_sets:
                            res = Fo.run(fl + ms, shots=shots, seed=seed, tag='win', score=score)
                            kwin = b - a + 1 + (0 if True else 0)
                            tot.setdefault('by_faults', {})
                            kf = str(len(fl + ms))
                            bf = tot['by_faults'].setdefault(kf, [0, 0, 0])
                            bf[0] += 1
                            bf[1] += res['ok']
                            bf[2] += res.get('wrong', 0)
                            tot['sets'] += 1
                            tot['accepted'] += res['ok']
                            tot['wrong'] += res.get('wrong', 0)
                            if res.get('wrong'):
                                g = res.get('gap_dB', [])
                                wg = [x for x, f in zip(g, res['F']) if 1 - f > 1e-6]
                                tot['gaps'] += wg
                                res_lines.append(dict(j=j, gate=gate, a=a, b=b, E=(ex, ez), masks=len(ms),
                                                      ok=res['ok'], wrong=res['wrong'], F=sorted(set(res['F'])),
                                                      gaps=wg))
                                print('qutrit %d gate %d layers %d-%d E=X^%dZ^%d masks %d: accepted %d wrong %d F %s '
                                      'gaps %s' % (j, gate, a, b, ex, ez, len(ms), res['ok'], res['wrong'],
                                                   sorted(set(res['F'])), [round(x, 1) for x in wg]), flush=True)
    print('BY_FAULTS sets, accepted shots, wrong shots:', json.dumps(tot.get('by_faults', {})), flush=True)
    print('TOTAL', json.dumps(dict(sets=tot['sets'], accepted=tot['accepted'], wrong=tot['wrong'],
                                   gaps_dB=[round(x, 1) for x in sorted(tot['gaps'])][:60])), flush=True)
    return dict(total=tot, failing=res_lines)


def _line_of(Fo, nl):
    if not hasattr(Fo, '_nl_line'):
        Fo._nl_line = {v: i for i, v in enumerate(Fo.nl_of) if v >= 0}
    return Fo._nl_line[nl]


def test_stuck(P, Fo, shots, seed, score, maxsets=6):
    cat = catalyst(P.path)
    prot = json.load(open(P.path[:-4] + '.protocol.json'))
    groups = prot['groups']
    w, reps = lightest(cat, 'X')
    # overlap of each group with each lightest X_L
    best = []
    for gi, B in enumerate(groups):
        for v in reps:
            supp = set(np.flatnonzero(v))
            best.append((len(supp & set(B)), gi, tuple(sorted(supp)), v))
    best.sort(key=lambda x: -x[0])
    gx = best[0][0]
    print('lightest X_L weight %d, %d representatives, g_X = %d, 2 + d_X - g_X = %d' % (w, len(reps), gx, 2 + w - gx),
          flush=True)
    meta = json.load(open(P.path[:-4] + '.meta.json'))
    out = []
    seen = 0
    for ov, gi, supp, v in best:
        if ov < gx or seen >= maxsets:
            break
        B = groups[gi]
        # control gi of every layer drives group gi: control 0 is the column qubit, control k the k-th copy
        for L in [prot['layers'][i] for i in (0, 5, 6, 11)]:
            r, gate = L['r'], L['gate']
            c = P.branchq[r]
            # the control of group gi in this layer: the qubit doing CC onto qutrit B[0] at a tick inside the layer
            cand = [(t, q) for q, ops in P.qops.items() for (t, k, o) in ops if k == 'CC' and o == B[0]
                    and L['t0'] <= P.orig.get(t, t) < L['t1']]
            if not cand:
                continue
            tcc, ctl = cand[0]
            ccs = sorted(t for (t, k, o) in P.qops[ctl] if k == 'CC' and L['t0'] <= P.orig.get(t, t) < L['t1'])
            # fan-out and unfan two-qubit gates (CX under SD6, H CZ H under SI1000, where an X on the control only
            # counts outside the H sandwich)
            cx = sorted(t for (t, k, o) in P.qops[ctl] if k in ('CXc', 'CXt', 'CZ'))
            hs = sorted(t for (t, k, o) in P.qops[ctl] if k == 'H')
            fo = max([t for t in cx if t < ccs[0]] + [t for t in hs if t < ccs[0]])
            uf = min([t for t in cx if t > ccs[-1]] + [t for t in hs if t > ccs[-1]])
            stick = [x for x in P.qlocs[ctl] if fo <= x[0] < ccs[0]]
            unstick = [x for x in P.qlocs[ctl] if ccs[-1] <= x[0] < uf and x[1] != 'HDEP2']
            if not stick or not unstick:
                print('group %d layer %d/%d: no stick/unstick locations' % (gi, gate, r))
                continue

            def xf(loc):
                tick, op, nl, k, side = loc
                if op == 'QDEP2':
                    return (nl, k, 1, 0, 0, 0) if side == 0 else (nl, k, 0, 0, 1, 0)
                if op == 'HDEP2':
                    return (nl, k, 1, 0, 0, 0)
                return (nl, k, 1, 0)
            Xs, Xu = xf(min(stick)), xf(max(unstick))
            rest = [j for j in supp if j not in B]
            comp = {}
            for e in (1, 2):
                fl = []
                for j in rest:
                    loc = min(x for x in P.tlocs[j] if x[0] > ccs[-1])
                    fl.append((loc[2], loc[3], (e * int(v[j])) % 3, 0))
                comp[e] = fl
            print('group %d %s (overlap %d with X_L on %s), layer gate %d r %d, control %s, stick tick %d, unstick '
                  'tick %d, completion on %s' % (gi, B, ov, supp, gate, r, meta['qubit_names'][ctl], min(stick)[0],
                                                 max(unstick)[0], rest), flush=True)
            for name, fl in (('stick + unstick', [Xs, Xu]), ('stick + unstick + X^1 completion', [Xs, Xu] + comp[1]),
                             ('stick + unstick + X^2 completion', [Xs, Xu] + comp[2])):
                res = Fo.run(fl, shots=shots, seed=seed, tag='stuck', score=score)
                out.append(dict(group=gi, gate=gate, r=r, set=name, **summary('  ' + name, len(fl), res)))
        seen += 1
    return out


def main():
    pir, q, test, shots, seed = sys.argv[1], float(sys.argv[2]), sys.argv[3], int(sys.argv[4]), int(sys.argv[5])
    score = {'1': True, '0': False, 'wrong': 'wrong'}[os.environ.get('SCORE', '1')]
    P = Pir(pir)
    Fo = Forcer(pir, q, workdir=os.path.join(HERE, '..', 'tmp', 'force_%s_%d' % (test, os.getpid())))
    print('PIR', pir, 'test', test, 'shots', shots, 'seed', seed, 'score', score, flush=True)
    if test == 'bracket':
        r = test_bracket(P, Fo, shots, seed, score)
    elif test == 'zl':
        r = test_zl(P, Fo, shots, seed, score)
    elif test == 'window':
        r = test_window(P, Fo, shots, seed, score, masks=os.environ.get('MASKS') == '1')
    elif test == 'stuck':
        r = test_stuck(P, Fo, shots, seed, score)
    else:
        raise SystemExit('unknown test ' + test)
    jo = os.environ.get('JSON_OUT')
    if jo:
        json.dump(r, open(jo, 'w'), indent=1, default=str)
    # the zero-rate twin and fault files are our own temporary files
    import shutil
    shutil.rmtree(Fo.wd, ignore_errors=True)


if __name__ == '__main__':
    main()
