"""Reviewer: yield census B = sum_f (r_f/p) [f alone rejected] from pass72's exhaustive single-fault files, split by
circuit part, as LADDER/REPORT.md section 3. Reads out/single/sf.<noise>.<p>.npz and the PIR (rates and qudits).

    python census72.py <pir> <sf npz> <p>
"""
import collections
import json
import sys

import numpy as np

NOISE = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')
NPAULI = dict(QDEP1=3, QDEP2=15, QXERR=1, QZERR=1, TDEP1=8, TDEP2=80, TXERR=2, TZERR=2, HDEP2=35)
PAIR = ('QDEP2', 'TDEP2', 'HDEP2')


def main():
    pir, sfp, p = sys.argv[1], sys.argv[2], float(sys.argv[3])
    meta = json.load(open(pir[:-4] + '.meta.json'))
    qn, tn = meta['qubit_names'], meta['qutrit_names']
    column = set()
    locs = []   # flat loc -> (op, rate, qudits, blk)
    blk = False
    for L in open(pir):
        s = L.split()
        if not s:
            continue
        if s[0] == 'BRANCHQ':
            column.add(int(s[2]))
        if s[0] == 'OFFLINE_BEGIN':
            blk = True
        elif s[0] == 'OFFLINE_END':
            blk = False
        if s[0] in NOISE:
            rate = float(s[1])
            tg = [int(x) for x in s[2:]]
            if s[0] in PAIR:
                for k in range(0, len(tg), 2):
                    locs.append((s[0], rate, (tg[k], tg[k + 1]), blk))
            else:
                for x in tg:
                    locs.append((s[0], rate, (x,), blk))
    d = np.load(sfp, allow_pickle=True)
    loc, st, op = d['loc'], d['status'], d['op']
    nexp = sum(NPAULI[o] for (o, r, q, b) in locs)
    print('locations', len(locs), 'expected faults', nexp, 'faults in file', len(loc))

    def part(o, q, b):
        if b:
            return 'factories (offline blocks)'
        if o in ('TDEP1', 'TXERR', 'TZERR'):
            n = tn[q[0]]
            return 'catalyst data' if n.startswith('cat.d') else 'catalyst ancillas'
        if o == 'TDEP2':
            names = [tn[x] for x in q]
            return 'catalyst data' if all(n.startswith('cat.d') for n in names) else 'catalyst TSUM (data-ancilla)'
        if o == 'HDEP2':
            return 'CC gates'
        names = [qn[x] for x in q]
        if any(n.startswith('p') and '_c' in n for n in names):
            return 'copies and flags'
        if any(x in column for x in q):
            return 'column qubits'
        if all(n.startswith('o_d') for n in names):
            return 'outer data'
        return 'outer ancillas'

    B = collections.Counter()
    Ball = collections.Counter()
    why = collections.Counter()
    for i in range(len(loc)):
        o, r, q, b = locs[loc[i]]
        assert o == op[i], (i, o, op[i])
        w = r / NPAULI[o] / p
        pt = part(o, q, b)
        Ball[pt] += w
        if st[i] >= 2:
            B[pt] += w
            why[{2: 'post-selected detector', 3: 'catalyst rule', 4: 'lambda'}[int(st[i])]] += w
    tot = sum(B.values())
    print('B = %.1f  ->  exp(-B p) = %.4f at p = %g' % (tot, np.exp(-tot * p), p))
    for k, v in B.most_common():
        print('  %-30s B %.1f  (%.1f%%)   of rate-weight %.1f' % (k, v, 100 * v / tot, Ball[k]))
    for k, v in why.most_common():
        print('  reason %-24s %.1f (%.1f%%)' % (k, v, 100 * v / tot))


if __name__ == '__main__':
    main()
