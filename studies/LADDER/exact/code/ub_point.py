"""LADDER exact, task 1 for any design point: explicit fault sets of the classes that need no point-specific search.

  c1   catalyst X_L (x_L support and exponents) made of idle faults right after the shift tick: X_L between the gates
  n1   one X-type fault on a boundary catalyst qutrit q right after the shift (it spans every gate-2 layer), and a
       measurement error on the Z-check ancilla that sees q in every catalyst cycle after it except the last one
       (all sign combinations)
  n2   the same X-type fault made after the first catalyst cycle of gate 2, masks on the remaining cycles but the last

    python3 ub_point.py <pir> <q> <f1 json> <out json> [per]
"""
import collections, itertools, json, os, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from pirmap import PirMap  # noqa: E402
from minimize import evaluate  # noqa: E402
from dec import Dec  # noqa: E402

pir, q, f1, outp = sys.argv[1:5]
per = int(sys.argv[5]) if len(sys.argv) > 5 else 512
M = PirMap(pir)
proto = json.load(open(pir[:-4] + '.protocol.json'))
xL = proto['cat_final']['xL']
cat = None
# parse: shift tick, catalyst Z checks (support -> ancilla TM ticks)
tick = -1
shift = None
zcheck = collections.defaultdict(list)       # support tuple -> list of (tick, ancilla)
pend = None
for line in open(pir):
    f = line.split()
    if not f:
        continue
    if f[0] == 'CATALYST':
        cat = [int(x) for x in f[4:] if not x.startswith('init')]
    if f[0] == 'TICK':
        tick += 1
        continue
    if f[0] == 'TX' and cat and all(int(x) in cat for x in f[1:]):
        shift = tick
    if f[0] == 'QLINK_CAT':
        pend = (f[2], tuple(int(x.split(':')[0]) for x in f[3:]))
        continue
    if f[0] in ('TM', 'TMX') and pend is not None:
        if pend[0] == 'Z':
            zcheck[pend[1]].append((tick, int(f[1])))
        pend = None
# first CC tick after the shift, in the PIR's own (compiled) ticks
tick = -1
cc_ticks = []
for line in open(pir):
    f = line.split()
    if not f:
        continue
    if f[0] == 'TICK':
        tick += 1
    elif f[0] == 'CC':
        cc_ticks.append(tick)
g2_first = min(t for t in cc_ticks if t > shift)


def loc(op, t, qs):
    c = [L['loc'] for L in M.locs if L['op'] == op and L['tick'] == t and L['q'] == tuple(qs)]
    return c[0] if len(c) == 1 else None


def idle(t, pos, x, z):
    for tt in range(t, t + 6):
        l = loc('TDEP1', tt, [cat[pos]])
        if l is not None and tt < g2_first:
            return [l, x, z, 0, 0]
    return None


sets = collections.OrderedDict()
supp = [i for i, v in enumerate(xL) if v]
sets['c1_XL_after_shift'] = [idle(shift + 1, i, xL[i], 0) for i in supp]
# boundary qutrits: in exactly one Z check
for pos in range(len(cat)):
    zs = [s for s in zcheck if pos in s]
    if len(zs) != 1:
        continue
    s = zs[0]
    cyc = sorted(t for t, a in zcheck[s] if t > shift)
    anc = dict(zcheck[s])
    f0 = idle(shift + 1, pos, 1, 0)
    if f0 is None:
        continue
    masks = []
    for t in cyc[:-1]:
        l = loc('TXERR', t, [anc[t]])
        masks.append(l)
    if None in masks:
        continue
    for vals in itertools.product((1, 2), repeat=len(masks)):
        sets['n1_q%d_masks_%s' % (pos, ''.join(map(str, vals)))] = [f0] + [[m, v, 0, 0, 0] for m, v in zip(masks, vals)]
    # n2: made after the first gate-2 cycle measurement (one idle after it), masks on the later cycles but the last
    t1 = cyc[0]
    l2 = None
    for tt in range(t1 + 1, t1 + 6):
        l2 = loc('TDEP1', tt, [cat[pos]])
        if l2 is not None:
            break
    if l2 is not None and len(cyc) >= 2:
        masks2 = [loc('TXERR', t, [anc[t]]) for t in cyc[1:-1]]
        for vals in itertools.product((1, 2), repeat=len(masks2)):
            sets['n2_q%d_masks_%s' % (pos, ''.join(map(str, vals)))] = [[l2, 1, 0, 0, 0]] + \
                [[m, v, 0, 0, 0] for m, v in zip(masks2, vals)]
    break                                   # one boundary qutrit is enough for an upper bound
sets = collections.OrderedDict((k, v) for k, v in sets.items() if v and None not in v)
names = list(sets)
D = Dec(pir, float(q), f1)
res = evaluate(pir, D, M, [sets[n] for n in names], per, outp + '.tmp')
out = []
print('shift tick', shift, 'gate-2 first layer', g2_first)
for n, r in zip(names, res):
    c = collections.Counter(zip(r[2], r[3]))
    out.append(dict(name=n, t=len(sets[n]), faults=sets[n], rf=[M.rf(f[0]) for f in sets[n]], per=per,
                    accfail=r[0] / per,
                    outcomes=sorted([[a, b, k / per] for (a, b), k in c.items()], key=lambda x: -x[2])))
    print('%-28s t=%d accfail %.4f  %s' % (n, len(sets[n]), r[0] / per, ' '.join(
        '1-F=%g,g=%.1f:%.3f' % (a, b, k / per) for (a, b), k in sorted(c.items(), key=lambda x: -x[1])[:4])))
json.dump(out, open(outp, 'w'), indent=1)
