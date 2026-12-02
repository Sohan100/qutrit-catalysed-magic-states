"""Yield census of pass72b, B = sum_f (r_f/p) Pr[f alone rejected], from the exhaustive single-fault files of
single72.py (several outcome draws per fault), split by circuit part, by stage and by rejection reason, as the
review's census72.py and LADDER/REPORT.md section 3. Also the single-fault verdict (accepted and wrong after
decoding).

    python census72.py <pir> <p> <stem of single72 outputs> [json out]
"""
import collections
import glob
import json
import sys

import numpy as np

NOISE = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')
NPAULI = dict(QDEP1=3, QDEP2=15, QXERR=1, QZERR=1, TDEP1=8, TDEP2=80, TXERR=2, TZERR=2, HDEP2=35)
PAIR = ('QDEP2', 'TDEP2', 'HDEP2')
REASON = {2: 'post-selected detector (catalyst preparation, copy flags)', 3: 'catalyst rule tl2s',
          4: 'final catalyst X syndrome', 5: 'lambda'}


def locations(pir):
    meta = json.load(open(pir[:-4] + '.meta.json'))
    column = set()
    locs = []
    tick = -1
    for L in open(pir):
        s = L.split()
        if not s:
            continue
        if s[0] == 'TICK':
            tick += 1
        if s[0] == 'BRANCHQ':
            column.add(int(s[2]))
        if s[0] in NOISE:
            rate = float(s[1])
            tg = [int(x) for x in s[2:]]
            ar = 2 if s[0] in PAIR else 1
            for k in range(0, len(tg), ar):
                locs.append((s[0], rate, tuple(tg[k:k + ar]), tick))
    assert len(locs) == meta['nloc'], (len(locs), meta['nloc'])
    return locs, column, meta


def part_of(o, q, qn, tn, column, colz_anc):
    if o in ('TDEP1', 'TXERR', 'TZERR'):
        return 'catalyst data' if tn[q[0]].startswith('cat.d') else 'catalyst ancillas'
    if o == 'TDEP2':
        names = [tn[x] for x in q]
        return 'catalyst data' if all(n.startswith('cat.d') for n in names) else 'catalyst cycles (data-ancilla gates)'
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


def main():
    pir, p, stem = sys.argv[1], float(sys.argv[2]), sys.argv[3]
    jout = sys.argv[4] if len(sys.argv) > 4 else None
    locs, column, meta = locations(pir)
    qn, tn = meta['qubit_names'], meta['qutrit_names']
    prot = json.load(open(pir[:-4] + '.protocol.json'))
    ph = {x['name']: x for x in prot['phases']}
    to = meta['tick_orig']
    t_cp1, t_fin = ph['catalyst_prep']['t1'], ph['final_check']['t0']
    t_op1 = ph['outer_prep']['t1']
    files = sorted(glob.glob(stem + '.t*.npz'))
    parts = [np.load(f, allow_pickle=True) for f in files]
    loc = np.concatenate([d['loc'] for d in parts])
    kk = np.concatenate([d['k'] for d in parts])
    st = np.concatenate([d['status'] for d in parts])
    F = np.concatenate([d['F'] for d in parts])
    samples = int(parts[0]['samples'])
    nexp = sum(NPAULI[o] for (o, r, q, t) in locs if r > 0)
    nf_file = len(set(zip(loc.tolist(), kk.tolist())))
    # per fault: rejection fraction
    key = loc.astype(np.int64) * 100 + kk.astype(np.int64)
    uk, inv = np.unique(key, return_inverse=True)
    nS = np.bincount(inv)
    nrej = np.bincount(inv, weights=(st != 0))
    floc = uk // 100
    rf = np.array([locs[l][1] / NPAULI[locs[l][0]] for l in floc]) / p
    prej = nrej / nS
    B = float(np.sum(rf * prej))
    mixed = int(np.sum((nrej > 0) & (nrej < nS)))
    by_part, all_part, by_reason, by_stage = (collections.Counter() for _ in range(4))
    colz_anc = set()
    w_shot = np.array([locs[l][1] / NPAULI[locs[l][0]] / p for l in loc]) / np.array([nS[i] for i in inv])
    pcache = {}
    for i in range(len(uk)):
        l = int(floc[i])
        o, r, q, t = locs[l]
        if l not in pcache:
            pt = part_of(o, q, qn, tn, column, colz_anc)
            ot = to[t]
            if o in ('QDEP1', 'QDEP2', 'QXERR', 'QZERR') and ot < t_op1 and pt in ('outer data', 'outer ancillas',
                                                                                  'column qubits'):
                sg = 'outer preparation'
            elif o in ('TDEP1', 'TDEP2', 'TXERR', 'TZERR') and ot < t_cp1:
                sg = 'catalyst preparation'
            elif ot >= t_fin:
                sg = 'final check and after'
            else:
                sg = 'gates'
            pcache[l] = (pt, sg)
        pt, sg = pcache[l]
        by_part[pt] += rf[i] * prej[i]
        all_part[pt] += rf[i]
        by_stage[sg] += rf[i] * prej[i]
    for code, name in REASON.items():
        by_reason[name] = float(np.sum(w_shot * (st == code)))
    acc = st == 0
    wrong = acc & (1 - F > 1e-6)
    res = dict(pir=pir, p=p, samples=samples, locations=len(locs), faults_expected=nexp, faults_in_files=nf_file,
               shots=int(len(st)), B=B, exp_minus_Bp=float(np.exp(-B * p)), faults_mixed=mixed,
               by_part={k: float(v) for k, v in by_part.most_common()},
               rate_weight_by_part={k: float(v) for k, v in all_part.items()},
               by_stage={k: float(v) for k, v in by_stage.most_common()},
               by_reason={k: float(v) for k, v in by_reason.items()},
               accepted_shots=int(acc.sum()), accepted_wrong_shots=int(wrong.sum()),
               faults_wrong=int(len(set(key[wrong].tolist()))), status_counts={int(c): int((st == c).sum()) for c in
                                                                               (0, 2, 3, 4, 5)})
    print('locations %d, faults expected %d, in files %d, shots %d (%d draws each)' % (
        len(locs), nexp, nf_file, len(st), samples))
    print('B = %.1f  ->  exp(-B p) = %.4f at p = %g; faults whose verdict depends on the draw: %d' % (
        B, np.exp(-B * p), p, mixed))
    for k, v in by_part.most_common():
        print('  %-40s B %7.1f  (%4.1f%%)   of rate-weight %.1f' % (k, v, 100 * v / B, all_part[k]))
    for k, v in by_stage.most_common():
        print('  stage %-34s B %7.1f  (%4.1f%%)' % (k, v, 100 * v / B))
    for k, v in by_reason.items():
        print('  reason %-60s %7.1f (%4.1f%%)' % (k, v, 100 * v / B))
    print('accepted shots %d, accepted and wrong after decoding %d (faults %d)' % (acc.sum(), wrong.sum(),
                                                                                     res['faults_wrong']))
    if jout:
        json.dump(res, open(jout, 'w'), indent=1)


if __name__ == '__main__':
    main()
