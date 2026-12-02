"""LADDER exact: candidate triples of X-type catalyst faults whose data errors add up to X_L (class 1), for the engine.

Each fault that touches Q only through catalyst Paulis has a data error at its first Q contact: the folded frame of
its first F event, or the pending Pauli of its first P event. We keep the X-type ones (no Z part) whose first contact
lies in [t_lo, t_hi], reduce them modulo the X-check row space, and list every triple with
    +-a_f +- a_g +- a_h = c x_L  (mod row space of H_X),  c in {1, 2},
and first contacts within `span` ticks of each other. Same-location triples are dropped.

    python3 xl_triples.py <pir> <singles.idx.json> <out json> <t_lo> <t_hi> <span> <jsonl> [<jsonl> ...]
"""
import collections, itertools, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

pir, idxp, outp = sys.argv[1:4]
t_lo, t_hi, span = int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6])
shots = sys.argv[7:]
idx = json.load(open(idxp))
proto = json.load(open(pir[:-4] + '.protocol.json'))
xL = proto['cat_final']['xL']
HX = proto['cat_final']['HX']
n = len(xL)


def reduce_basis(rows):
    """reduced row echelon form over Z3: list of (row, pivot column)"""
    M = [[x % 3 for x in r] for r in rows]
    piv = []
    r = 0
    for c in range(len(M[0]) if M else 0):
        i = next((i for i in range(r, len(M)) if M[i][c]), None)
        if i is None:
            continue
        M[r], M[i] = M[i], M[r]
        inv = 1 if M[r][c] == 1 else 2
        M[r] = [x * inv % 3 for x in M[r]]
        for k in range(len(M)):
            if k != r and M[k][c]:
                f = M[k][c]
                M[k] = [(x - f * y) % 3 for x, y in zip(M[k], M[r])]
        piv.append(c)
        r += 1
    return [(M[i], piv[i]) for i in range(r)]


BASIS = reduce_basis(HX)


def canon(a):
    v = [x % 3 for x in a]
    for b, p in BASIS:
        if v[p]:
            c = v[p]
            v = [(x - c * y) % 3 for x, y in zip(v, b)]
    return tuple(v)


first = {}
for path in shots:
    for line in open(path):
        d = json.loads(line)
        j = d['j']
        if j in first:
            continue
        ft = d.get('ft', '').split()
        if not ft or any(e[0] in 'CR' for e in ft):
            first[j] = None
            continue
        e = ft[0]
        if e[0] == 'F':
            t, a, b = e[1:].split(':')
            a = [int(c) for c in a]
            b = [int(c) for c in b]
        else:
            t, pos, xz = e[1:].split(':')
            a = [0] * n
            b = [0] * n
            a[int(pos)] = int(xz[0])
            b[int(pos)] = int(xz[1])
        first[j] = (int(t), tuple(a), tuple(b))
X = [(j, v[0], canon(v[1])) for j, v in first.items() if v and not any(v[2]) and any(v[1]) and t_lo <= v[0] <= t_hi]
print('X-type faults in window', len(X))
bycanon = collections.defaultdict(list)
for j, t, c in X:
    bycanon[c].append((j, t))
targets = [canon([c * x for x in xL]) for c in (1, 2)]
neg = lambda v: tuple((-x) % 3 for x in v)
add = lambda u, v: tuple((x + y) % 3 for x, y in zip(u, v))
trip = set()
Xs = sorted(X, key=lambda e: e[1])
for i in range(len(Xs)):
    jf, tf, cf = Xs[i]
    for k in range(i + 1, len(Xs)):
        jg, tg, cg = Xs[k]
        if tg - tf > span:
            break
        if idx[jg][0] == idx[jf][0]:
            continue
        for T in targets:
            for sg in (cg, neg(cg)):
                need = add(T, neg(add(cf, sg)))
                for want in (need, neg(need)):
                    for jh, th in bycanon.get(want, ()):
                        if max(tf, tg, th) - min(tf, tg, th) > span:
                            continue
                        if len({idx[jf][0], idx[jg][0], idx[jh][0]}) < 3:
                            continue
                        trip.add(tuple(sorted((jf, jg, jh))))
print('candidate triples', len(trip))
json.dump(dict(sets=sorted(trip)), open(outp, 'w'))
