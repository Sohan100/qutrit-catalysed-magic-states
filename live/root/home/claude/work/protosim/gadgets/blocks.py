"""Repetition blocks of protosim (agent G1): fan-out trees, CC layers, strips, flags and the post-fan-out
correction of the baseline (spec Sec. 7.1 steps 3-4, 8 and the knobs of Sec. 7.2).

A block is a dict
  r        branch bit (index of the column qubit in outer['column'])
  qubits   global qubit ids, qubits[0] = the column qubit itself, qubits[1:] = copies
  anc      global ids of the inner-check ancillas (check k = Z_{qubits[k]} Z_{qubits[k+1]}), or None
  n        len(qubits)
All functions take absolute ticks and return the next free tick.  Ops go through the builder API of spec
Sec. 8 (core.ir.Circuit or post.stimbuild.StimBuilder for qubit-only tests).
"""
import json
import os

import numpy as np

from . import outer as _outer

HERE = os.path.dirname(os.path.abspath(__file__))
TABLES = os.path.join(HERE, 'tables')


# ---------------------------------------------------------------------------------------------------------------
def fanout_layers(n):
    """CX layers of the doubling tree on local indices 0..n-1 (0 = source): layer k copies indices
    0..2^k-1 onto 2^k..2^(k+1)-1.  Depth ceil(log2 n)."""
    layers = []
    have = 1
    while have < n:
        layers.append([(i, i + have) for i in range(have) if i + have < n])
        have *= 2
    return layers


def alloc_block(c, r, col_id, n, prefix='b', inner=True, copies=None):
    """Block of n qubits on column qubit col_id (branch bit r).  copies: reuse these ids instead of new ones."""
    if copies is None:
        copies = [c.qubit('%s%d_c%d' % (prefix, r, i)) for i in range(1, n)]
    assert len(copies) == n - 1
    anc = [c.qubit('%s%d_a%d' % (prefix, r, k)) for k in range(n - 1)] if inner else None
    return dict(r=r, qubits=[col_id] + list(copies), anc=anc, n=n)


def emit_fanout(c, t_reset, t_cx, blocks):
    """R on all copies at t_reset (None = no reset), CX layers at t_cx, t_cx+1, ...  Returns next tick."""
    if t_reset is not None:
        cps = [q for b in blocks for q in b['qubits'][1:]]
        if cps:
            c.op(t_reset, 'R', cps)
    depth = max((len(fanout_layers(b['n'])) for b in blocks), default=0)
    for k in range(depth):
        pairs = []
        for b in blocks:
            L = fanout_layers(b['n'])
            if k < len(L):
                for i, j in L[k]:
                    pairs += [b['qubits'][i], b['qubits'][j]]
        if pairs:
            c.op(t_cx + k, 'CX', pairs)
    return t_cx + depth


def fanout_depth(n):
    return len(fanout_layers(n))


def emit_unfan(c, t0, blocks):
    """Reverse fan-out (CX layers in reverse order).  Returns next tick."""
    depth = max((len(fanout_layers(b['n'])) for b in blocks), default=0)
    for k in range(depth):
        pairs = []
        kk = depth - 1 - k
        for b in blocks:
            L = fanout_layers(b['n'])
            # align the last layers: a shallower block unfans in the last ticks
            off = depth - len(L)
            if 0 <= kk - off < len(L):
                for i, j in L[kk - off]:
                    pairs += [b['qubits'][i], b['qubits'][j]]
        if pairs:
            c.op(t0 + k, 'CX', pairs)
    return t0 + depth


def emit_flags(c, t, blocks, tags=('PS', 'ZS', 'FLAG', 'PASS')):
    """M on all copies (ideal value 0 after an unfan) with one absolute detector each.  Returns (recs, dets)."""
    cps = [q for b in blocks for q in b['qubits'][1:]]
    recs = list(c.op(t, 'M', cps)) if cps else []
    dets = [c.detector([(1, r)], kind='Q', tags=tuple(tags)) for r in recs]
    return recs, dets


def emit_strip_mx(c, t, blocks):
    """MX on all copies at tick t, CQZ of every record onto the block's column qubit at tick t+1 (classical,
    executed before the ops of t+1).  Returns (recs, t+1)."""
    cps = [q for b in blocks for q in b['qubits'][1:]]
    recs = list(c.op(t, 'MX', cps)) if cps else []
    pairs = []
    i = 0
    for b in blocks:
        for q in b['qubits'][1:]:
            pairs.append((recs[i], b['qubits'][0]))
            i += 1
    if pairs:
        c.op(t + 1, 'CQZ', pairs)
    return recs, t + 1


def emit_layer_spatial(c, t, block, cat_data):
    """Copy i of the block controls catalyst qutrit i, one tick."""
    assert block['n'] == len(cat_data), 'spatial layer needs n2 controls'
    c.op(t, 'CC', [(block['r'], block['qubits'][i], cat_data[i]) for i in range(len(cat_data))])
    return t + 1


def emit_layer_seq(c, t0, block, groups, cat_data):
    """Control k (block['qubits'][k]) drives catalyst positions groups[k], one per tick.  Returns next tick."""
    assert len(groups) == block['n']
    T = max(len(g) for g in groups)
    for j in range(T):
        trip = [(block['r'], block['qubits'][k], cat_data[g[j]]) for k, g in enumerate(groups) if j < len(g)]
        c.op(t0 + j, 'CC', trip)
    return t0 + T


# ---------------------------------------------------------------------------------------------------------------
# expanded Z rounds (inner checks + lifted outer Z checks) and the post-fan-out correction

def inner_slots(outer, block, nslots):
    """Two CX slots (A, B) for the inner checks of a block: check k uses slot A for qubits[k] and slot B for
    qubits[k+1]; A must be free for the column qubit in the outer Z-only schedule."""
    q = outer['column'][block['r']] if outer['family'] != 'shor' else None
    used = set()
    if q is not None:
        for s in outer['sched']['Z']:
            for k, qq in s:
                if qq == q:
                    used.add(k)
    free = [k for k in range(1, nslots + 1) if k not in used]
    A = free[0]
    B = [k for k in range(1, nslots + 1) if k != A][0]
    return A, B


def expanded_zround(c, t0, outer, blocks, outer_checks=True, noiseless=False):
    """One round of the Z checks of the expanded code: the outer Z checks (ancillas outer['zanc_ids'], Z-only
    schedule, column qubit as block representative) and the inner checks of every block (ancillas block['anc']).
    Returns (outer_recs, inner_recs [per block list of n-1 records], next tick)."""
    K = outer['sched']['nz']
    zc = _outer.zchecks_of(outer, which='Z') if outer_checks else []
    extra = []
    inner_anc = []
    for b in blocks:
        A, B = inner_slots(outer, b, K)
        for k in range(b['n'] - 1):
            a = b['anc'][k]
            extra.append((A, b['qubits'][k], a))
            extra.append((B, b['qubits'][k + 1], a))
            inner_anc.append(a)
    # inner ancillas are reset/measured with the outer Z ancillas: append them as Z checks with explicit slots
    zc_all = list(zc)
    ex_by_anc = {}
    for k, ctl, a in extra:
        ex_by_anc.setdefault(a, []).append((k, ctl))
    for a in inner_anc:
        zc_all.append((a, ex_by_anc[a]))
    zr, _, tn = _outer.emit_round(c, t0, zchecks=zc_all, nslots=K, noiseless=noiseless)
    nout = len(zc)
    outer_recs = zr[:nout]
    inner_recs = []
    i = nout
    for b in blocks:
        inner_recs.append(zr[i:i + b['n'] - 1])
        i += b['n'] - 1
    return outer_recs, inner_recs, tn


def outer_lut2(outer, blocks, wmax=None, path=None):
    """LUT2 table for the outer X correction after the fan-out: syndrome bit k = outer Z check k, correction =
    minimum-weight X error on the outer data, a column qubit replaced by its whole block.  Targets:
    outer data ids then the copies of every block (block order).  Dense for r <= 16, else sparse up to wmax."""
    HZ = np.array(outer['HZ'], dtype=np.uint8)
    r, n = HZ.shape
    col_block = {}
    for bi, b in enumerate(blocks):
        col_block[outer['column'][b['r']]] = bi
    ncopies = sum(b['n'] - 1 for b in blocks)
    ntg = n + ncopies
    offs = []
    o = n
    for b in blocks:
        offs.append(o)
        o += b['n'] - 1
    # BFS over syndromes by error weight
    synd_of = [int(''.join(str(int(x)) for x in HZ[:, q][::-1]), 2) for q in range(n)]   # little-endian bits
    best = {0: ()}
    frontier = [((), 0)]
    dense = r <= 16
    full = 1 << r
    reach = 1 << _outer.gf2_rank(HZ)
    if wmax is None:
        wmax = 99 if dense else 3
    w = 0
    while frontier and w < wmax and len(best) < reach:
        w += 1
        nxt = []
        for e, s in frontier:
            start = e[-1] + 1 if e else 0
            for q in range(start, n):
                s2 = s ^ synd_of[q]
                if s2 not in best:
                    best[s2] = e + (q,)
                    nxt.append((e + (q,), s2))
        frontier = nxt

    def vec(e):
        v = ['0'] * ntg
        for q in e:
            v[q] = '1'
            if q in col_block:
                bi = col_block[q]
                for i in range(blocks[bi]['n'] - 1):
                    v[offs[bi] + i] = '1'
        return ''.join(v)
    tab = dict(format='protosim-LUT2-v1', code=outer['name'], corrects='X', n=ntg, r=r,
               index='little-endian base 2: idx = sum_i s_i 2^i', rows='outer HZ',
               note='minimum-weight X correction of the outer code, column qubits expanded to whole blocks; '
                    'targets = outer data then the copies of every block',
               max_weight=max(len(e) for e in best.values()), entries_count=len(best))
    if dense:
        zero = '0' * ntg
        tab['dense'] = True
        tab['table'] = ''.join(vec(best[i]) if i in best else zero for i in range(full))
    else:
        tab['dense'] = False
        tab['default'] = 'zero'
        tab['wmax'] = wmax
        tab['entries'] = {''.join(str((s >> i) & 1) for i in range(r)): vec(e) for s, e in best.items()}
    if path:
        os.makedirs(os.path.dirname(path), exist_ok=True)
        with open(path, 'w') as f:
            json.dump(tab, f)
    return tab


def lut2_targets(outer, blocks):
    return list(outer['data_ids']) + [q for b in blocks for q in b['qubits'][1:]]


def post_fanout_correction(c, t0, outer, blocks, rounds, prep_recs, tracker, tags=('PS', 'ZS', 'PASS'),
                           table=None, corr_tick=True):
    """Spec 7.1 step 4: `rounds` rounds of the expanded Z checks, detectors (inner round 1 absolute, outer round 1
    against the last preparation round, then differences), REPMAJ (mode ref) per block, LUT2 on
    MAJ(post) xor MAJ(prep) of every outer Z check, one correction tick (identity slots on the outer data and the
    blocks).  prep_recs: per outer Z check the list of preparation records.  Returns next tick."""
    t = t0
    post = [[] for _ in outer['HZ']]
    inner = [[[] for _ in range(b['n'] - 1)] for b in blocks]
    for rnd in range(rounds):
        orec, irec, t = expanded_zround(c, t, outer, blocks)
        for a, rr in enumerate(orec):
            tracker.update(('Z', a), rr, tags, mode='diff')
            post[a].append(rr)
        for bi, b in enumerate(blocks):
            for k, rr in enumerate(irec[bi]):
                tracker.update(('I', b['r'], k), rr, tags, mode='abs' if rnd == 0 else 'diff')
                inner[bi][k].append(rr)
    tc = t
    c.rtdec(tc, 'REPMAJ', mode='ref',
            blocks=[dict(qubits=b['qubits'], checks=[[rr for rr in inner[bi][k]] for k in range(b['n'] - 1)])
                    for bi, b in enumerate(blocks)])
    if table is None:
        table = outer_lut2(outer, blocks)
    syn = []
    for a in range(len(outer['HZ'])):
        syn.append([[[(1, rr)] for rr in post[a]], [[(1, rr)] for rr in prep_recs[a]]])
    c.rtdec(tc, 'LUT2', table=table, targets=lut2_targets(outer, blocks), syndrome=syn)
    if corr_tick:
        ids = list(outer['data_ids']) + [q for b in blocks for q in b['qubits'][1:]]
        c.op(tc, 'I', ids)
    return tc + 1
