"""R5C campaign plan: one entry per laptop job, N fixed by priority (p block, then interleaved streams).
    python3 plan.py <block> > plan_<block>.json        block: 1e-3, 5e-4, 2e-3, 3e-4, 1e-4
N = BASE[block] + 10 * rank; inside a block every stream (design x kind) is spread evenly: chunk i of a stream with n
chunks gets the key (i + 0.5) / n, ties keep the stream order below.  Seeds follow the R5C scheme (NOTES.md)."""
import json, sys

BASE = {'1e-3': 100, '5e-4': 10000, '2e-3': 20000, '3e-4': 30000, '1e-4': 40000}
P = {'1e-3': '0.001', '5e-4': '0.0005', '2e-3': '0.002', '3e-4': '0.0003', '1e-4': '0.0001'}
NOISE = {'dev17l': 'SI1000', 'dev22q': 'SD6', 'dev18j': 'SI1000', 'dev22j': 'SD6', 's3a': 'SI1000', 's3as': 'SD6'}
S3BLK = {'dev17l': 80000, 'dev22q': 81000, 'dev18j': 82000, 'dev22j': 83000, 's3a': 84000, 's3as': 85000}
S3OFF = {'1e-3': 1, '5e-4': 201, '2e-3': 401, '3e-4': 501, '1e-4': 601}       # first seed offset of the p sub-block
S2BLK = {('s2k', 'SI1000'): 86001, ('s2k', 'SD6'): 86501, ('s2qj', 'SI1000'): 87001, ('s2qj', 'SD6'): 87501}
S2OFF = {'1e-3': 0, '5e-4': 150, '3e-4': 300, '1e-4': 400}


def streams(block):
    """(stream name, list of job dicts) in tie order; counts and sizes per block"""
    p = P[block]
    out = []
    if block == '1e-3':
        s3 = [('dev22q', 20, 200000, 4), ('dev17l', 32, 200000, 4), ('dev22j', 33, 80000, 3), ('dev18j', 33, 80000, 3),
              ('s3as', 10, 200000, 3), ('s3a', 8, 150000, 3)]          # (design, chunks, shots, first index after CMP 1-14)
        s2 = [('s2k', 'SD6', 54, 7000), ('s2k', 'SI1000', 24, 15000), ('s2qj', 'SD6', 20, 12000)]
        reuse = [('rcg_dev22q', 'dev22q', ['s%d' % s for s in list(range(51101, 51107)) + list(range(51111, 51117)) + list(range(51121, 51127))]),
                 ('rcg_dev17l', 'dev17l', ['s%d' % s for s in range(51001, 51007)])]
        z2g = [('s2qj', 'SI1000', ['s%d' % s for s in range(72001, 72008)], 87121),
               ('s2qj', 'SD6', ['s%d' % s for s in range(72101, 72106)], 87621)]
        deep = [('rdv_dev18j', 'dev18j', 'vol', ['s522%02d' % i for i in range(1, 7)]), ('rdv_dev22j', 'dev22j', 'vol', ['s523%02d' % i for i in range(1, 7)]),
                ('rdg_dev18j', 'dev18j', 'g3m', ['s522%02d' % i for i in range(3, 7)]), ('rdg_dev22j', 'dev22j', 'g3m', ['s523%02d' % i for i in range(3, 7)])]
    elif block == '5e-4':
        s3 = [('dev22q', 16, 250000, 1), ('dev17l', 16, 250000, 1), ('dev22j', 17, 120000, 1), ('dev18j', 17, 120000, 1),
              ('s3as', 6, 250000, 1), ('s3a', 8, 200000, 1)]
        s2 = [('s2k', 'SD6', 17, 12000), ('s2k', 'SI1000', 10, 20000), ('s2qj', 'SD6', 4, 37500), ('s2qj', 'SI1000', 3, 50000)]
        reuse, deep = [], []
        z2g = [('s2qj', 'SI1000', ['s%d' % s for s in range(72202, 72205)], 87271),
               ('s2qj', 'SD6', ['s%d' % s for s in range(72301, 72305)], 87771)]
    elif block == '2e-3':          # set 3 only; per-attempt cost about 1.5x (compact, s3a) to 2x (deep) of 1e-3
        s3 = [('dev22q', 7, 150000, 1), ('dev17l', 7, 150000, 1), ('dev22j', 10, 50000, 1), ('dev18j', 10, 50000, 1),
              ('s3as', 7, 150000, 1), ('s3a', 10, 100000, 1)]
        s2, reuse, z2g, deep = [], [], [], []
    elif block in ('3e-4', '1e-4'):
        big = block == '1e-4'
        s3 = [('dev22q', 3, 340000, 1), ('dev17l', 3, 340000, 1), ('dev22j', 5, 200000, 1), ('dev18j', 5, 200000, 1),
              ('s3as', 3, 340000, 1), ('s3a', 4, 250000, 1)]
        s2 = [('s2k', 'SD6', 4, 25000), ('s2k', 'SI1000', 4, 25000), ('s2qj', 'SD6', 4, 50000), ('s2qj', 'SI1000', 4, 50000)]
        if not big:
            s2[0] = ('s2k', 'SD6', 6, 25000); s2[1] = ('s2k', 'SI1000', 6, 25000)
        reuse, deep = [], []
        # Z2G on R2K's held-out pass chunks of this p (pass stages done by R2K's krun ho mode)
        rk = {'3e-4': {'SI1000': ['s54121', 's54122'], 'SD6': ['s54131', 's54132']},
              '1e-4': {'SI1000': ['s54101', 's54102', 's54103', 's54104'], 'SD6': ['s54111', 's54112', 's54113', 's54114']}}[block]
        h0 = {'3e-4': (86001 + 390, 86501 + 390), '1e-4': (86001 + 490, 86501 + 490)}[block]
        z2g = [('s2k', 'SI1000', rk['SI1000'], h0[0] - len(rk['SI1000'])), ('s2k', 'SD6', rk['SD6'], h0[1] - len(rk['SD6']))]
    else:
        raise SystemExit('block %s not planned yet' % block)
    for d, n, shots, i0 in s3:
        js = []
        for i in range(n):
            seed = S3BLK[d] + S3OFF[block] + i0 - 1 + i
            js.append(dict(kind='s3', design=d, noise=NOISE[d], p=p, seed=seed, shots=shots,
                           out='{DATA}/R5C_campaign/%s_%s_%s' % (d, NOISE[d], p), name='%s_%s_s%d' % (d, p, seed)))
        out.append((d, js))
    for d, nz, n, att in s2:
        b = S2BLK[(d, nz)] + S2OFF[block]
        out.append(('%s_%s' % (d, nz), [dict(kind=d, design=d, noise=nz, p=p, seed=b + i, shots=att,
                                            name='%s_%s_%s_s%d' % (d, nz, p, b + i)) for i in range(n)]))
    for nm, d, seeds in reuse:
        out.append((nm, [dict(kind='rcg', design=d, noise=NOISE[d], p=p, src=s, name='rcg_%s_%s_%s' % (d, p, s)) for s in seeds]))
    for d, nz, srcs, h0 in z2g:
        out.append(('z2g_%s_%s' % (d, nz), [dict(kind='z2g', design=d, noise=nz, p=p, hseed=h0 + i, src=s, srcdir=('R4S_set2a/ho' if d == 's2qj' else 'R2K_set2b/ch'),
                                                name='z2g_%s_%s_%s_%s_h%d' % (d, nz, p, s, h0 + i)) for i, s in enumerate(srcs)]))
    for nm, d, k, srcs in deep:
        if k == 'vol':
            out.append((nm, [dict(kind='rdv', design=d, noise=NOISE[d], p=p, srcs=srcs, name='rdv_%s_%s' % (d, p))]))
        else:
            out.append((nm, [dict(kind='rdg', design=d, noise=NOISE[d], p=p, src=s, name='rdg_%s_%s_%s' % (d, p, s)) for s in srcs]))
    return out


def plan(block):
    ss = streams(block)
    keyed = []
    for si, (nm, js) in enumerate(ss):
        n = len(js)
        for i, j in enumerate(js):
            keyed.append(((i + 0.5) / n, si, i, nm, j))
    keyed.sort(key=lambda t: (t[0], t[1], t[2]))
    rows = []
    for rank, (_, _, _, nm, j) in enumerate(keyed):
        j = dict(j, stream=nm, N=BASE[block] + 10 * rank)
        rows.append(j)
    return rows


if __name__ == '__main__':
    rows = plan(sys.argv[1])
    json.dump(rows, sys.stdout, indent=0)
    sys.stderr.write('%d jobs, N %d..%d\n' % (len(rows), rows[0]['N'], rows[-1]['N']))
