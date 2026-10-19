"""List the failures of an arm in rank order with their score, chunk row, F and fired preparation detectors."""
import sys, os, json, gzip
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, 'stack7'))
import points as P
sys.path.insert(0, P.CODE['r2i'])
import r2i_table as T
arm_name, meta_f = sys.argv[1], sys.argv[2]
stems = P.stems_of(sys.argv[3:])
noise = P.noise_of(stems[0])
meta = json.load(open(meta_f))
prepd = set(i for i, g in enumerate(meta['det_tags']) if ('CPI' in g or 'CPREP' in g))
arm = {'pass:C': ('pass', 'C'), 'pass:CD': ('pass', 'CD'), 'grow:ZM+C': ('grow', 'CA')}[arm_name]
chs = [T.load_chunk({'tag': s, 'out': s}, noise) for s in stems]
nt = sum(r['n_total'] for r in chs)
s, b, ids = T.arm_arrays(chs, arm)
fin = np.isfinite(s); s, b, ids = s[fin], b[fin], ids[fin]
o = np.argsort(s, kind='stable')
rows_cache = {}
for rank, j in enumerate(o):
    if b[j] > 1e-6:
        ci, rid = ids[j] // 10 ** 7, ids[j] % 10 ** 7
        if ci not in rows_cache:
            f = stems[ci] + ('.jsonl.gz' if os.path.exists(stems[ci] + '.jsonl.gz') else '.jsonl')
            op = gzip.open if f.endswith('.gz') else open
            rows = []
            with op(f, 'rt') as fh:
                for line in fh:
                    d = json.loads(line)
                    if d.get('st') in ('accepted', 'completed') and 'fin' in d:
                        rows.append(d)
            rows_cache[ci] = rows
        d = rows_cache[ci][rid]
        pd = sorted(set(d['det']) & prepd)
        print('rank %d Y %.4f score %.3g bad %.3f chunk %s row %d s %d nf %d prepdets %s' % (rank, (rank + 1) / nt, s[j], b[j], os.path.basename(stems[ci]), rid, d['s'], d['nf'], pd))
        if rank / nt > float(sys.argv[-1] if sys.argv[-1].replace('.', '').isdigit() else 0.4):
            break
