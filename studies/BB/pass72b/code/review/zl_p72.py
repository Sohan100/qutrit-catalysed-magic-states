"""Reviewer: claim 3 on pass72 itself. Z_L of [[19,1,6]]_3 (weight 6) right before gate 1, plus a control flip, through
pass72's own catalyst rule and joint GARI-NMS-8 decoder (force72.Forcer, zero-rate twin written under review/tmp).

    python zl_p72.py <pir> <q> <r> <shots>
"""
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(1, '@QCAT_ROOT@/studies/BB/pass72/code')
from brk import Pir  # noqa: E402
from zl_test import lightest_zl  # noqa: E402
from force72 import Forcer  # noqa: E402


def main():
    pir, q, r, shots = sys.argv[1], float(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4])
    P = Pir(pir)
    # two-qutrit gate ticks per qutrit (TSUM, TSUMI) in the main circuit
    tsum = {}
    tick, blk = -1, False
    for L in P.lines:
        s = L.split()
        if not s:
            continue
        if s[0] == 'OFFLINE_BEGIN':
            blk = True
        elif s[0] == 'OFFLINE_END':
            blk = False
        elif s[0] == 'TICK' and not blk:
            tick = int(L.split('#')[1].split()[0])
        elif s[0] in ('TSUM', 'TSUMI') and not blk:
            for x in s[1:]:
                tsum.setdefault(int(x), []).append(tick)
    cat = json.load(open(pir[:-4] + '.catalyst.json'))
    cat = cat[0] if isinstance(cat, list) else cat
    w, v = lightest_zl(cat)
    supp = [j for j in range(len(v)) if v[j]]
    T1 = min(min(P.cct[j]) for j in supp)
    lastT = max(t for j in supp for t in tsum.get(j, []) if t < T1)
    print('Z_L weight', w, 'support', supp, 'first CC', T1, 'last TSUM on the support before it', lastT)
    zf = {1: [], 2: []}
    for j in supp:
        first = min(P.cct[j])
        cand = [x for x in P.tlocs[j] if lastT < x[0] < first]
        x = max(cand)
        for s in (1, 2):
            zf[s].append((x[2], x[3], 0, (s * int(v[j])) % 3))
    b1, b2 = P.bracket(r, 0), P.bracket(r, 1)

    def X(loc):
        tick, op, nl, k, side = loc
        if op == 'QDEP2':
            return (nl, k, 1, 0, 0, 0) if side == 0 else (nl, k, 0, 0, 1, 0)
        if op == 'HDEP2':
            return (nl, k, 1, 0, 0, 0)
        return (nl, k, 1, 0)
    X1, X2, X3, X4 = X(b1['Xb']), X(b1['Xa']), X(b2['Xb']), X(b2['Xa'])
    Fo = Forcer(pir, q, workdir=os.path.join(HERE, 'tmp', 'force'))
    sets = []
    for s in (1, 2):
        sets += [('Z_L^%d' % s, zf[s]), ('Z_L^%d + X2 (stays)' % s, zf[s] + [X2]),
                 ('Z_L^%d + X3 X4' % s, zf[s] + [X3, X4]), ('Z_L^%d + X1 X2' % s, zf[s] + [X1, X2])]
    sets += [('X2 alone (stays)', [X2]), ('X1 X2 X3 X4', [X1, X2, X3, X4])]
    for name, fl in sets:
        res = Fo.run(fl, shots=shots, seed=5, tag='zlp72')
        out = {k: (sorted(set(v)) if k in ('F', 'nev', 'Fpsi_only') else v) for k, v in res.items()}
        print('%-24s faults %d %s' % (name, len(fl), json.dumps(out)), flush=True)


if __name__ == '__main__':
    main()
