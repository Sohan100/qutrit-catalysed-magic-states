"""Engine noise locations on the Steane block qutrits (and none of the catalyst data qutrits) of a set-2a PIR (main circuit, not the OFFLINE factory blocks),
for the single-fault census (agent R3S).  Locations follow engine/src/circuit.h: every noise line in PIR order holds
nt / arity consecutive locations (arity 2 for TDEP2, QDEP2, HDEP2).
    python3 census_locs.py <pir> <out.json>      -> {"ranges": [[lo, hi], ...], "n": .., "by_op": {..}}"""
import sys, json
from collections import Counter
pir, out = sys.argv[1], sys.argv[2]
NOISE2 = {'TDEP2', 'QDEP2', 'HDEP2'}
NOISE1 = {'TDEP1', 'TXERR', 'TZERR', 'QDEP1', 'QXERR', 'QZERR'}
lines = open(pir).read().splitlines()
data = []
for l in lines:
    if l.startswith('CATALYST '):
        data = [int(x) for x in l.split()[4:] if not x.startswith('init')]
        break
dset0 = set(data)
blk = set()
pend = None
for l in lines:
    f = l.split()
    if f and f[0] == 'QLINK_CATBLOCK':
        pend = f[1]
    elif f and f[0] in ('TM', 'TMX') and pend is not None:
        blk.update(int(x) for x in f[1:])
        pend = None
dset = blk - dset0
loc = 0
tick = -1
inblk = False
sel = []
by_op = Counter()
for l in lines:
    f = l.split()
    if not f or f[0].startswith('#'):
        continue
    op = f[0]
    if op == 'OFFLINE_BEGIN':
        inblk = True
        continue
    if op == 'OFFLINE_END':
        inblk = False
        continue
    if op == 'TICK':
        if not inblk:
            tick += 1
        continue
    if op in NOISE1 or op in NOISE2:
        tg = [int(x) for x in f[2:]]
        ar = 2 if op in NOISE2 else 1
        for i in range(0, len(tg), ar):
            grp = tg[i:i + ar]
            # qutrit targets: TDEP*, TXERR, TZERR and the second target of HDEP2 (first is a qubit)
            if op.startswith('T'):
                hit = any(q in dset for q in grp) and not any(q in dset0 for q in grp)
            elif op == 'HDEP2':
                hit = grp[1] in dset
            else:
                hit = False
            if hit and not inblk:
                sel.append(loc)
                by_op[op] += 1
            loc += 1
ranges = []
for x in sel:
    if ranges and ranges[-1][1] == x:
        ranges[-1][1] = x + 1
    else:
        ranges.append([x, x + 1])
json.dump(dict(ranges=ranges, n=len(sel), nloc=loc, by_op=dict(by_op)), open(out, 'w'))
print('locations %d of %d on catalyst data, %d ranges, by op %s' % (len(sel), loc, len(ranges), dict(by_op)))
