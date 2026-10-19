"""Info-only preparation (P circuits) plus a catalyst restart on preparation patterns that signal a data error.
The preparation detectors (tag CPI) of the qsurf 3x3 catalyst are: X checks cycle 1 absolute (4), cycle 2 minus
cycle 1 (4), Z checks cycle 2 minus cycle 1 (4).  Policy 'strict': restart if any CPI detector fired (the production
rule, with restart).  Policy 'soft': restart unless every fired CPI detector belongs to X checks whose pattern is
'cycle 1 fired and the cycle-2 difference fired' (a cycle-1 readout error).  Restarted attempts are replaced by fresh
attempts with the same statistics (the waiting cost is priced by the W2 runs).  Aborted rows are not stored, so the
restart fraction among them is taken equal to that among stored rows (the copy flags fire after the preparation).
    python p_restart.py <out.json> <pir meta.json> <stem glob> [...]"""
import sys, os, json, gzip
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'stack7'))
import points as P
sys.path.insert(0, P.CODE['r2i'])
import r2i_table as T
out_f, meta_f = sys.argv[1], sys.argv[2]
stems = P.stems_of(sys.argv[3:])
noise = P.noise_of(stems[0])
meta = json.load(open(meta_f))
cpi = [i for i, g in enumerate(meta['det_tags']) if 'CPI' in g]
# pair X detectors of the same check: cycle-1 absolute (one record term) and the cycle-2 difference (two terms)
pir = meta_f[:-10] + '.pir'
terms = {}
for l in open(pir):
    f = l.split()
    if f and f[0] == 'DET' and int(f[1]) in cpi:
        terms[int(f[1])] = (f[2], [int(x.split(':')[1]) for x in f[4:]])
c1 = {d: t[1][0] for d, t in terms.items() if 'XS' in t[0] and len(t[1]) == 1}            # record of cycle 1
c2 = {d: t[1] for d, t in terms.items() if 'XS' in t[0] and len(t[1]) == 2}
pair = {}
for d2, recs in c2.items():
    for d1, r1 in c1.items():
        if r1 in recs:
            pair[d1] = d2
soft_ok = set()
for d1, d2 in pair.items():
    soft_ok.add(frozenset([d1, d2]))
def restart(fired, policy):
    fs = [d for d in fired if d in terms]
    if not fs:
        return False
    if policy == 'strict':
        return True
    rest = set(fs)
    for d1, d2 in pair.items():
        if d1 in rest and d2 in rest:
            rest -= {d1, d2}
    return len(rest) > 0
res = dict(noise=noise, pairs=len(pair), arms={})
chs, flags = [], {'strict': [], 'soft': []}
ntot = 0; nrows = 0; nrs = {'strict': 0, 'soft': 0}
for st in stems:
    r = T.load_chunk({'tag': st, 'out': st}, noise)
    if 'pass_rec' not in r:
        continue
    f = st + '.jsonl.gz' if os.path.exists(st + '.jsonl.gz') else st + '.jsonl'
    op = gzip.open if f.endswith('.gz') else open
    rows = []
    with op(f, 'rt') as fh:
        for line in fh:
            d = json.loads(line)
            if d.get('st') in ('accepted', 'completed') and 'fin' in d:
                rows.append(d['det'])
    rs = {p: np.array([restart(d, p) for d in rows]) for p in ('strict', 'soft')}
    for p in rs:
        nrs[p] += int(rs[p].sum()); flags[p].append(rs[p])
    nrows += len(rows); ntot += r['n_total']
    chs.append(r)
for p in ('strict', 'soft'):
    frac = nrs[p] / nrows
    res['restart_frac_' + p] = frac
for name, arm in (('pass:C', ('pass', 'C')), ('grow:ZM+C', ('grow', 'CA'))) + ((('pass:CD', ('pass', 'CD')),) if all('pass_D' in r for r in chs) else ()):
    if name.startswith('grow') and not all('grow_prod' in r for r in chs):
        continue
    s, b, ids = T.arm_arrays(chs, arm)
    ci = ids // 10 ** 7; rid = ids % 10 ** 7
    for p in ('plain', 'strict', 'soft'):
        if p == 'plain':
            keep = np.ones(len(s), bool); nt = ntot
        else:
            keep = np.array([not flags[p][c][i] for c, i in zip(ci, rid)])
            nt = ntot * (1 - res['restart_frac_' + p])
        res['arms']['%s/%s' % (name, p)] = P.curve(s[keep], b[keep], nt, None)
json.dump(res, open(out_f, 'w'), indent=1)
print('restart fraction strict %.4f soft %.4f (rows %d, attempts %d)' % (res['restart_frac_strict'], res['restart_frac_soft'], nrows, ntot))
for k, c in res['arms'].items():
    print('%-22s Ymax %.4f ' % (k, c['Ymax']) + ' '.join('Y@%g=%.4f(k%d)' % (e['target'], e['Y'], e['k']) for e in c['y_at_p'] if e['target'] in (1e-5, 3e-6, 1e-6)))
