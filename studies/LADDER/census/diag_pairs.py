"""What are the two-fault pairs that are accepted one at a time but rejected together by lambda?

    python3 diag_pairs.py <name> <noise> [--shots N]

strat k=2 (abort=1, outall=1, logf=1). For every shot whose two faults are each accepted alone (census) and that is
rejected by lambda only, we record whether a real-time outer decoder (rt field, rt_outer_x) changed the frame, which
qudits the faults sit on, and the fault ticks relative to the column windows. Writes census/res/<tag>.diag.json.
"""
import json, os, subprocess, sys
from collections import Counter
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from census import Census, NP, CEN, ENG, NL, pauli, role_weights, ROLES  # noqa: E402


def main():
    a = sys.argv[1:]
    shots = 300000
    if '--shots' in a:
        i = a.index('--shots'); shots = int(a[i + 1]); del a[i:i + 2]
    name, noise = a
    C = Census(name, noise)
    fz = np.load('%s/res/%s.faults.npz' % (CEN, C.tag))
    accp = {(int(l), int(k)): 1 - n / s for l, k, n, s in zip(fz['loc'], fz['k'], fz['nrej'], fz['S'])}
    kof = {op: {tuple(pauli(op, k)): k for k in range(NP[op])} for op in NP}
    rtx = C.prot.get('rt_outer_x', [])
    rt_ids = {e['id']: e for e in rtx}
    out = '%s/tmp/%s.diag.jsonl' % (CEN, C.tag)
    subprocess.run([ENG, C.pir, 'strat', 'k=2', 'shots=%d' % shots, 'seed=4242', 'abort=1', 'outall=1', 'logf=1',
                    'out=' + out], capture_output=True, text=True, check=True)
    rows = [json.loads(l) for l in open(out)]
    os.remove(out)
    keep = [d for d in rows if d.get('st') in ('accepted', 'completed') and 'fin' in d]
    tmp = '%s/tmp/%s.diagb.jsonl' % (CEN, C.tag)
    with open(tmp, 'w') as fh:
        for d in keep:
            fh.write(json.dumps(d) + NL)
    sh = C.A.load(tmp)
    D = sh['D']
    ps = D[:, C.ps].any(axis=1)
    tl = C.A.cser.accept_matrix2(D)
    lam, syn0 = C.A.catfinal.decode([d['fin'] for d in keep], correct=False)
    lamonly = (~ps) & tl & syn0 & (lam != 1)
    n_lam_pairs = 0
    rt_used = Counter()
    kinds = Counter()
    rt_any_acc = 0
    n_acc_both = 0
    examples = []
    for i, d in enumerate(keep):
        fs = []
        for f in d['fl']:
            l = f[0]
            op = C.locs[l][0]
            fs.append((l, kof[op][tuple(f[1:5])]))
        both = accp[fs[0]] == 1 and accp[fs[1]] == 1
        if not both:
            continue
        n_acc_both += 1
        rt = d.get('rt', [])
        if sh['ok'][i] and rt:
            rt_any_acc += 1
        if not lamonly[i]:
            continue
        n_lam_pairs += 1
        ids = sorted(set(x[0] for x in rt))
        rt_used['rt fired' if ids else 'no rt'] += 1
        desc = []
        for l, k in fs:
            op, rate, tg, tick = C.locs[l]
            w = role_weights(op, k, C.qroles[l])
            pp = pauli(op, k)
            xz = ('X' if (pp[0] or pp[2]) else '') + ('Z' if (pp[1] or pp[3]) else '')
            desc.append('%s %s:%s' % (op, ROLES[int(np.argmax(w))], xz))
        kinds[' + '.join(sorted(desc))] += 1
        if len(examples) < 12:
            examples.append(dict(faults=[dict(loc=l, op=C.locs[l][0], tick=C.locs[l][3], targets=list(C.locs[l][2]),
                                              pauli=pauli(C.locs[l][0], k)) for l, k in fs],
                                 rt=rt, rt_entries=[rt_ids.get(x) for x in ids]))
    res = dict(name=name, noise=noise, shots=shots, n_both_accepted_alone=n_acc_both,
               n_lambda_only_rejected=n_lam_pairs, rt=dict(rt_used), kinds=kinds.most_common(15),
               accepted_with_rt=rt_any_acc, examples=examples)
    json.dump(res, open('%s/res/%s.diag.json' % (CEN, C.tag), 'w'), indent=1)
    print(json.dumps({k: v for k, v in res.items() if k != 'examples'}, indent=1))
    for e in examples[:6]:
        print(json.dumps(e))


if __name__ == '__main__':
    main()
