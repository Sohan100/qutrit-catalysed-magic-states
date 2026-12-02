"""Outer qubit codes of protosim (agent G1): code data, check schedules, syndrome-extraction gadgets.

Code dict schema ``protosim-outer-v1`` (all indices local, 0..n-1, unless a key says ``_ids``):

  name, family ('surface' | 'bb' | 'shor'), n, k, d, dX, dZ
  HX, HZ          lists of 0/1 rows over the n data qubits
  xL, zL          0/1 vectors of the logical pair the pass acts on (xL . zL = 1 mod 2); zL is the column
  column          w data indices, column[r] is the qubit whose Z value is branch bit r (the block representative)
  bit_of          n entries: branch bit carried by each data qubit (-1 = none). Shor: every qubit of block r
  xmask           for every X check (row of HX), the w-bit list of branch bits it flips (QLINK_OUTX mask)
  zcol            for every Z check, the branch bits r whose column qubit lies in the check. The lifted check of
                  the expanded code uses the column qubit itself as the block representative, so its support is
                  the outer support (spec Sec. 7.1 step 4)
  zkind           for every Z check, 'outer' or 'inner' (Shor: all inner)
  sched           dict: 'Z' -> per Z check a list of (slot, data) CX slots of the Z-only round,
                        'full' -> {'X': per X check [(slot, data)], 'Z': per Z check [(slot, data)]},
                        'nz', 'nfull' -> number of CX slots (ticks) of each round kind
                  Z check: CX data -> ancilla.  X check: CX ancilla -> data.
  geometry        family specific (surface: rows, cols, coordinates; bb: cells; shor: blocks)
  data_ids        global qubit ids, filled in when a protocol allocates the code (``alloc``)

The schedule functions only use local indices. ``emit_round`` places one syndrome round into any circuit
object that has the builder API of spec Sec. 8 (core.ir.Circuit, or post.stimbuild.StimBuilder).
"""
import itertools
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
WORK = os.path.abspath(os.path.join(HERE, '..', '..'))
BB42_JSON = os.path.join(WORK, 'bb42_data.json')


# ---------------------------------------------------------------------------------------------------------------
# GF(2) helpers

def gf2_rref(M):
    M = np.array(M, dtype=np.uint8) % 2
    M = M.copy()
    rows, cols = M.shape
    piv = []
    r = 0
    for c in range(cols):
        if r >= rows:
            break
        nz = np.flatnonzero(M[r:, c])
        if len(nz) == 0:
            continue
        p = r + nz[0]
        if p != r:
            M[[r, p]] = M[[p, r]]
        for rr in range(rows):
            if rr != r and M[rr, c]:
                M[rr] ^= M[r]
        piv.append(c)
        r += 1
    return M[:r], piv


def gf2_rank(M):
    if len(M) == 0:
        return 0
    return gf2_rref(M)[0].shape[0]


def gf2_nullspace(M):
    """Basis of {x : M x = 0} over GF(2), as rows."""
    M = np.array(M, dtype=np.uint8) % 2
    n = M.shape[1]
    R, piv = gf2_rref(M)
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = np.zeros(n, dtype=np.uint8)
        v[f] = 1
        for i, p in enumerate(piv):
            if R[i, f]:
                v[p] = 1
        basis.append(v)
    return np.array(basis, dtype=np.uint8).reshape(len(basis), n)


def in_rowspace(M, v):
    return gf2_rank(np.vstack([M, v])) == gf2_rank(M)


def popcount(x):
    return bin(x).count('1')


def code_distance(Hcheck, Hother, limit_dim=24):
    """d of the logical operators that commute with the rows of Hcheck (kernel of Hcheck) modulo rowspace(Hother).
    Returns the minimum weight of a kernel vector outside rowspace(Hother) (exhaustive, kernel dim <= limit_dim)."""
    Hcheck = np.array(Hcheck, dtype=np.uint8)
    Hother = np.array(Hother, dtype=np.uint8)
    K = gf2_nullspace(Hcheck)
    dim, n = K.shape
    if dim > limit_dim:
        return None
    # logical classes are detected by a complete set of dual logicals: vectors y in ker(Hother) not in
    # rowspace(Hcheck).  x (in ker Hcheck) is a stabilizer iff y . x = 0 for all such y.
    Ky = gf2_nullspace(Hother)
    duals = []
    cur = gf2_rref(Hcheck)[0] if len(Hcheck) else np.zeros((0, n), dtype=np.uint8)
    for v in Ky:
        if gf2_rank(np.vstack([cur, v])) > cur.shape[0]:
            cur = np.vstack([cur, v])
            duals.append(v)
    toint = lambda v: int(''.join(str(int(b)) for b in v[::-1]), 2)
    Kint = [toint(v) for v in K]
    Dint = [toint(v) for v in duals]
    best = None
    x = 0
    for i in range(1, 1 << dim):
        # Gray code step
        j = (i & -i).bit_length() - 1
        x ^= Kint[j]
        w = popcount(x)
        if best is not None and w >= best:
            continue
        if any(popcount(x & y) & 1 for y in Dint):
            best = w
    return best


# ---------------------------------------------------------------------------------------------------------------
# rotated surface code (qubit version of thresh/circuits/surface.py), also rectangular

ORDER_Z = [(0, 0), (0, 1), (1, 0), (1, 1)]   # NW, NE, SW, SE (CX data -> ancilla)
ORDER_X = [(0, 0), (1, 0), (0, 1), (1, 1)]   # NW, SW, NE, SE (CX ancilla -> data)


def surface_layout(R, C):
    """Plaquettes of the R x C rotated surface code in the thresh convention.  Data (r, c) has index r*C + c.
    Plaquette (i, j), -1 <= i <= R-1, -1 <= j <= C-1, covers (i,j) NW, (i,j+1) NE, (i+1,j) SW, (i+1,j+1) SE;
    X type if i+j even.  Weight-2 Z plaquettes on the top and bottom rows (horizontal pairs), weight-2 X
    plaquettes on the left and right columns (vertical pairs)."""
    data = {(r, c): r * C + c for r in range(R) for c in range(C)}
    plaqs = []
    for i in range(-1, R):
        for j in range(-1, C):
            typ = 'X' if (i + j) % 2 == 0 else 'Z'
            bulk = 0 <= i <= R - 2 and 0 <= j <= C - 2
            if not bulk:
                if i in (-1, R - 1) and 0 <= j <= C - 2:
                    if typ != 'Z':
                        continue
                elif j in (-1, C - 1) and 0 <= i <= R - 2:
                    if typ != 'X':
                        continue
                else:
                    continue
            supp = [(i + a, j + b) for a in (0, 1) for b in (0, 1) if 0 <= i + a < R and 0 <= j + b < C]
            plaqs.append(dict(i=i, j=j, type=typ, supp=supp))
    return data, plaqs


def surface_code(R, C=None, col=None, xrow=0):
    """Rotated surface code with R rows and C columns (qubit version).  Zbar = Z on one column (weight R = dZ),
    Xbar = X on row ``xrow`` (weight C = dX).  ``col=None`` picks the column whose qubits lie in as many Z checks
    as possible (maximise the minimum, then the total; ties -> the most central column)."""
    C = R if C is None else C
    data, plaqs = surface_layout(R, C)
    n = R * C
    zp = [p for p in plaqs if p['type'] == 'Z']
    xp = [p for p in plaqs if p['type'] == 'X']
    nz_of = np.zeros(n, dtype=int)
    for p in zp:
        for rc in p['supp']:
            nz_of[data[rc]] += 1
    if col is None:
        def score(c):
            cnt = [nz_of[data[(r, c)]] for r in range(R)]
            return (min(cnt), sum(cnt), -abs(c - (C - 1) / 2.0))
        col = max(range(C), key=score)
    column = [data[(r, col)] for r in range(R)]
    HX = np.zeros((len(xp), n), dtype=np.uint8)
    HZ = np.zeros((len(zp), n), dtype=np.uint8)
    for a, p in enumerate(xp):
        for rc in p['supp']:
            HX[a, data[rc]] = 1
    for a, p in enumerate(zp):
        for rc in p['supp']:
            HZ[a, data[rc]] = 1
    xL = np.zeros(n, dtype=np.uint8)
    zL = np.zeros(n, dtype=np.uint8)
    for c in range(C):
        xL[data[(xrow, c)]] = 1
    for q in column:
        zL[q] = 1
    bit_of = [-1] * n
    for r, q in enumerate(column):
        bit_of[q] = r
    xmask = [[int(HX[a, q]) for q in column] for a in range(len(xp))]
    zcol = [[r for r, q in enumerate(column) if HZ[a, q]] for a in range(len(zp))]
    # schedules (thresh N orders)
    def slots(p, order):
        out = []
        for k, (di, dj) in enumerate(order):
            rc = (p['i'] + di, p['j'] + dj)
            if rc in data:
                out.append((k + 1, data[rc]))
        return out
    schedZ = [slots(p, ORDER_Z) for p in zp]
    schedX = [slots(p, ORDER_X) for p in xp]
    code = dict(
        format='protosim-outer-v1', name='surface_%dx%d' % (R, C), family='surface', n=n, k=1,
        d=min(R, C), dX=C, dZ=R,
        HX=HX.tolist(), HZ=HZ.tolist(), xL=xL.tolist(), zL=zL.tolist(),
        column=column, bit_of=bit_of, xmask=xmask, zcol=zcol, zkind=['outer'] * len(zp),
        sched=dict(Z=schedZ, full=dict(X=schedX, Z=schedZ), nz=4, nfull=4),
        geometry=dict(rows=R, cols=C, col=col, xrow=xrow,
                      data_rc=[[q // C, q % C] for q in range(n)],
                      xplaq=[[p['i'], p['j']] for p in xp], zplaq=[[p['i'], p['j']] for p in zp],
                      z_per_qubit=nz_of.tolist(),
                      note='data (r,c) -> r*C+c, row 0 on top; plaquette (i,j) covers (i,j),(i,j+1),(i+1,j),'
                           '(i+1,j+1); Z check CX order NW,NE,SW,SE; X check order NW,SW,NE,SE'),
    )
    return code


# ---------------------------------------------------------------------------------------------------------------
# Shor code [[m^2, 1, m]]

def shor_code(m=7):
    """Shor code: blocks B_r (r = 0..m-1) of qubits m*r + i.  Z checks Z_i Z_{i+1} inside blocks (inner),
    X checks X^{(x)m}_{B_r} X^{(x)m}_{B_{r+1}}.  Zbar = Z on qubit 0 of every block (the column), Xbar = X on B_0.
    Every qubit of block r carries branch bit r."""
    n = m * m
    HZ, HX = [], []
    zcol = []
    for r in range(m):
        for i in range(m - 1):
            row = [0] * n
            row[m * r + i] = row[m * r + i + 1] = 1
            HZ.append(row)
            zcol.append([r] if i == 0 else [])
    for r in range(m - 1):
        row = [0] * n
        for i in range(m):
            row[m * r + i] = row[m * (r + 1) + i] = 1
        HX.append(row)
    column = [m * r for r in range(m)]
    zL = [0] * n
    for q in column:
        zL[q] = 1
    xL = [0] * n
    for i in range(m):
        xL[i] = 1
    bit_of = [q // m for q in range(n)]
    xmask = [[1 if rr in (r, r + 1) else 0 for rr in range(m)] for r in range(m - 1)]
    # Z-only round: inner chain of block r, check (r,i) between qubits i and i+1: slot 1 uses qubit i,
    # slot 2 uses qubit i+1 (each qubit at most once per slot)
    schedZ = []
    for r in range(m):
        for i in range(m - 1):
            schedZ.append([(1, m * r + i), (2, m * r + i + 1)])
    # full round: Z checks in slots 1-2; X check r alternates between its two blocks, B_r[i] in slot 3+2i and
    # B_{r+1}[i] in slot 4+2i (check r+1 uses B_{r+1}[i] in slot 3+2i, so no qubit is used twice in a slot).
    # Visiting B_r and then B_{r+1} would let one ancilla X fault after the 7th CX leave X on a whole block,
    # which is Xbar: an undetectable weight-1 logical.  Interleaved, every hook is a partial block (detected).
    schedX = []
    for r in range(m - 1):
        schedX.append([(3 + 2 * i, m * r + i) for i in range(m)] + [(4 + 2 * i, m * (r + 1) + i) for i in range(m)])
    code = dict(
        format='protosim-outer-v1', name='shor_%d' % n, family='shor', n=n, k=1, d=m, dX=m, dZ=m,
        HX=HX, HZ=HZ, xL=xL, zL=zL, column=column, bit_of=bit_of, xmask=xmask, zcol=zcol,
        zkind=['inner'] * len(HZ),
        sched=dict(Z=schedZ, full=dict(X=schedX, Z=schedZ), nz=2, nfull=2 + 2 * m),
        geometry=dict(m=m, blocks=[[m * r + i for i in range(m)] for r in range(m)],
                      note='block r = qubits m*r..m*r+m-1; Z check (r,i) = Z_{mr+i} Z_{mr+i+1}; '
                           'X check r = X on B_r and B_{r+1}; Zbar = Z on qubit 0 of every block'),
    )
    return code


# ---------------------------------------------------------------------------------------------------------------
# bivariate bicycle [[42,6,6]] (self-dual, H_X = H_Z)

BB_L, BB_M = 7, 3
BB_OFFS_L = [(0, 0), (1, 2), (5, 2), (6, 0)]    # L-qubit offsets (da, db) of the check of cell (a, b)
BB_OFFS_R = [(0, 0), (1, 0), (2, 1), (6, 1)]    # R-qubit offsets


def bb_cell_index(a, b):
    return BB_M * (a % BB_L) + (b % BB_M)


def bb_term_qubit(c, term):
    """Data qubit touched by the check of cell c through term ('L', i) or ('R', i)."""
    a, b = divmod(c, BB_M)
    side, i = term
    da, db = (BB_OFFS_L if side == 'L' else BB_OFFS_R)[i]
    q = bb_cell_index(a + da, b + db)
    return q if side == 'L' else 21 + q


# default interleaved schedule: candidate 70589 of gadgets/bbsched/all.txt (140016 valid depth-8 schedules from
# gadgets/bbsched/bbsched.cpp).  Screening with stim's search_for_undetectable_logical_errors (gadgets/README.md):
# 6-round SD6 memory with event sets <= 4 and degree <= 4: no logical below 6 in either basis; 1-round memory with
# event sets <= 6 and degree <= 8: no logical below 6 (only 3 of 291 screened schedules pass this; the first
# candidate, 35222, has weight-5 logicals).  Deeper multi-round searches exceed the memory budget, so 6 is an upper
# bound that the bounded searches could not lower.
# Tick k (1..8): X checks use term BB_SCHED_X[k-1], Z checks use term BB_SCHED_Z[k-1].
BB_SCHED_X = [('L', 0), ('R', 0), ('R', 1), ('L', 1), ('L', 2), ('R', 2), ('R', 3), ('L', 3)]
BB_SCHED_Z = [('R', 1), ('L', 1), ('L', 2), ('R', 3), ('R', 2), ('L', 3), ('L', 0), ('R', 0)]


def bb42_code(row=0, schedule=None, basis='rows'):
    """[[42,6,6]] of @QCAT_ROOT@/root/home/claude/work/bb42_data.json with logical ell = 1 = 'L row 0' (row index ``row`` of
    the six 'rows' logicals).  ``schedule`` = (termsX, termsZ), two lists of 8 terms ('L'|'R', i) giving the
    term each check type uses in CX tick 1..8.  Default: BB_SCHED_X, BB_SCHED_Z.
    basis='mixed' (one magic state, set-2 surface-catalyst variant): logical ``row`` of the round-optimal basis
    'alt_basis_mixed' (row 0: Zbar = y-loop L column 3 + R column 4, weight 6, dual Xbar of weight 7); the other
    five logicals are gauge qubits (prepared in |+>, never controlled)."""
    d = json.load(open(BB42_JSON))
    n = d['n']
    HX = np.zeros((21, n), dtype=np.uint8)
    for r, ch in enumerate(d['checks']):
        HX[r, ch['support_columns']] = 1
    HZ = HX.copy()
    if basis == 'mixed':
        alt = d['alt_basis_mixed']
        zb = dict(alt['zbar'][row], name='mixed Z%d' % (row + 1))
        xb = dict(alt['xbar'][row], name='mixed X%d' % (row + 1))
    else:
        zb = d['zbar'][row]
        xb = d['xbar'][row]
    column = list(zb['columns'])
    zL = np.zeros(n, dtype=np.uint8)
    zL[column] = 1
    xL = np.zeros(n, dtype=np.uint8)
    xL[xb['columns']] = 1
    bit_of = [-1] * n
    for r, q in enumerate(column):
        bit_of[q] = r
    xmask = [[int(HX[a, q]) for q in column] for a in range(21)]
    zcol = [[r for r, q in enumerate(column) if HZ[a, q]] for a in range(21)]
    # check that the terms reproduce the supports
    for c in range(21):
        supp = sorted([bb_term_qubit(c, ('L', i)) for i in range(4)] + [bb_term_qubit(c, ('R', i)) for i in range(4)])
        assert supp == sorted(d['checks'][c]['support_columns']), (c, supp)
    if schedule is None:
        schedule = (BB_SCHED_X, BB_SCHED_Z)
    tX, tZ = schedule
    sched = None
    if tX is not None:
        schedX = [[(k + 1, bb_term_qubit(c, tX[k])) for k in range(8)] for c in range(21)]
        schedZ_full = [[(k + 1, bb_term_qubit(c, tZ[k])) for k in range(8)] for c in range(21)]
        sched = dict(Z=schedZ_full, full=dict(X=schedX, Z=schedZ_full), nz=8, nfull=8,
                     termsX=[list(t) for t in tX], termsZ=[list(t) for t in tZ])
    if basis == 'mixed':
        other = [dict(name='mixed Z%d' % (j + 1), columns=d['alt_basis_mixed']['zbar'][j]['columns']) for j in range(6)]
    else:
        other = [dict(name=d['zbar'][j]['name'], columns=d['zbar'][j]['columns']) for j in range(6)]
    code = dict(
        format='protosim-outer-v1', name=('bb42m%d' % row) if basis == 'mixed' else ('bb42_row%d' % row),
        family='bb', n=n, k=6, d=6, dX=6, dZ=6,
        HX=HX.tolist(), HZ=HZ.tolist(), xL=xL.tolist(), zL=zL.tolist(),
        column=column, bit_of=bit_of, xmask=xmask, zcol=zcol, zkind=['outer'] * 21, sched=sched,
        logical_name=zb['name'],
        other_logicals=other,
        geometry=dict(l=BB_L, m=BB_M, offsL=BB_OFFS_L, offsR=BB_OFFS_R,
                      note='cell (a,b) -> c = 3a+b; qubit c = L of cell c, 21+c = R of cell c; check c of cell c'),
    )
    return code


# ---------------------------------------------------------------------------------------------------------------
# verification

def verify_code(code, distance=True):
    """Checks: HX HZ^T = 0, k, logical pair, column = support of zL, masks, schedules valid (each data qubit
    and each check at most once per slot, the slots cover the support, X/Z interleaving commutes)."""
    HX = np.array(code['HX'], dtype=np.uint8)
    HZ = np.array(code['HZ'], dtype=np.uint8)
    n = code['n']
    out = {}
    out['commute'] = bool(not ((HX.astype(int) @ HZ.T.astype(int)) % 2).any())
    k = n - gf2_rank(HX) - gf2_rank(HZ)
    out['k'] = k
    xL = np.array(code['xL'], dtype=np.uint8)
    zL = np.array(code['zL'], dtype=np.uint8)
    out['xL_commutes_HZ'] = bool(not ((HZ.astype(int) @ xL) % 2).any())
    out['zL_commutes_HX'] = bool(not ((HX.astype(int) @ zL) % 2).any())
    out['xL.zL'] = int(xL.astype(int) @ zL % 2)
    out['xL_not_stab'] = not in_rowspace(HX, xL)
    out['zL_not_stab'] = not in_rowspace(HZ, zL)
    out['column_is_zL'] = sorted(code['column']) == sorted(np.flatnonzero(zL).tolist())
    # masks
    ok = True
    for a in range(len(HX)):
        m = [int(HX[a, q]) for q in code['column']]
        if code['family'] == 'shor':
            mm = code['geometry']['m']
            blocks = code['geometry']['blocks']
            m = [int(all(HX[a, q] for q in blocks[r])) for r in range(mm)]
        ok &= (m == code['xmask'][a])
        ok &= (sum(m) % 2 == 0)
    out['masks_ok'] = bool(ok)
    # schedules
    if code.get('sched'):
        out['sched'] = check_schedule(code)
    if distance:
        out['dZ'] = code_distance(HX, HZ)      # Z logicals: kernel of HX modulo rowspace HZ
        out['dX'] = code_distance(HZ, HX)
    return out


def check_schedule(code):
    """Validate the Z-only and the full schedule."""
    HX = np.array(code['HX'], dtype=np.uint8)
    HZ = np.array(code['HZ'], dtype=np.uint8)
    res = {}
    for kind in ('Z', 'full'):
        if kind == 'Z':
            lists = [('Z', a, s) for a, s in enumerate(code['sched']['Z'])]
            K = code['sched']['nz']
        else:
            lists = [('X', a, s) for a, s in enumerate(code['sched']['full']['X'])] + \
                    [('Z', a, s) for a, s in enumerate(code['sched']['full']['Z'])]
            K = code['sched']['nfull']
        ok = True
        used = {}
        when = {}
        for typ, a, s in lists:
            H = HX if typ == 'X' else HZ
            supp = sorted(q for _, q in s)
            ok &= supp == sorted(np.flatnonzero(H[a]).tolist())
            slots = [k for k, _ in s]
            ok &= len(set(slots)) == len(slots) and all(1 <= k <= K for k in slots)
            for k, q in s:
                key = (k, q)
                if key in used:
                    ok = False
                used[key] = (typ, a)
                when[(typ, a, q)] = k
        # commutation of interleaved X/Z checks: for every pair, #shared qubits with X slot < Z slot is even
        comm = True
        if kind == 'full':
            for ax in range(len(HX)):
                for az in range(len(HZ)):
                    shared = np.flatnonzero(HX[ax] & HZ[az])
                    if len(shared) == 0:
                        continue
                    cnt = sum(1 for q in shared if when[('X', ax, q)] < when[('Z', az, q)])
                    if cnt % 2:
                        comm = False
        res[kind] = dict(valid=bool(ok), commute=bool(comm), slots=K)
    return res


# ---------------------------------------------------------------------------------------------------------------
# BB schedule search: 8 ticks, X and Z checks interleaved.  In each tick all X checks use one term and all Z checks
# one term (translation invariance); a tick must pair an X term on one side with a Z term on the other side.

def bb_schedule_candidates(limit=None):
    """All interleaved depth-8 schedules (termsX, termsZ) that are valid and commute, up to the choice listed
    first.  Pure Python with pruning: the commutation condition is a parity per displacement."""
    L = BB_OFFS_L
    Rr = BB_OFFS_R

    def disp(o1, o2):
        return ((o2[0] - o1[0]) % BB_L, (o2[1] - o1[1]) % BB_M)
    # For X check at cell c and Z check at cell c', shared L qubit through X term i and Z term i' iff
    # c + l_i = c' + l_i'  ->  c - c' = l_i' - l_i.  Group the (i, i') pairs by displacement.
    pairs = {}
    for side, offs in (('L', L), ('R', Rr)):
        for i in range(4):
            for i2 in range(4):
                dsp = disp(offs[i], offs[i2])   # = l_i2 - l_i
                pairs.setdefault(dsp, []).append((side, i, i2))
    found = []
    ticks = range(8)
    for xl_ticks in itertools.combinations(ticks, 4):
        xr_ticks = [t for t in ticks if t not in xl_ticks]
        for pXL in itertools.permutations(range(4)):
            for pXR in itertools.permutations(range(4)):
                tX = {}
                for t, i in zip(xl_ticks, pXL):
                    tX[('L', i)] = t
                for t, i in zip(xr_ticks, pXR):
                    tX[('R', i)] = t
                for pZR in itertools.permutations(range(4)):
                    tZ = {}
                    for t, i in zip(xl_ticks, pZR):
                        tZ[('R', i)] = t
                    for pZL in itertools.permutations(range(4)):
                        for t, i in zip(xr_ticks, pZL):
                            tZ[('L', i)] = t
                        good = True
                        for dsp, lst in pairs.items():
                            cnt = 0
                            for side, i, i2 in lst:
                                if tX[(side, i)] < tZ[(side, i2)]:
                                    cnt += 1
                            if cnt & 1:
                                good = False
                                break
                        if good:
                            termsX = [None] * 8
                            termsZ = [None] * 8
                            for key, t in tX.items():
                                termsX[t] = key
                            for key, t in tZ.items():
                                termsZ[t] = key
                            found.append((termsX, termsZ))
                            if limit and len(found) >= limit:
                                return found
    return found


# ---------------------------------------------------------------------------------------------------------------
# allocation and emission (builder API of spec Sec. 8)

def alloc(c, code, prefix='o', xanc=True, zanc=True):
    """Allocate data and one ancilla per check in circuit ``c``.  Returns a copy of ``code`` with
    data_ids, zanc_ids, xanc_ids (global qubit ids)."""
    code = dict(code)
    code['data_ids'] = [c.qubit('%s_d%d' % (prefix, i)) for i in range(code['n'])]
    code['zanc_ids'] = [c.qubit('%s_z%d' % (prefix, a)) for a in range(len(code['HZ']))] if zanc else []
    code['xanc_ids'] = [c.qubit('%s_x%d' % (prefix, a)) for a in range(len(code['HX']))] if xanc else []
    return code


def emit_round(c, t0, zchecks=(), xchecks=(), extra_cx=None, nslots=None, noiseless=False, data_reset=None,
               x_links=True, reset_tick=None):
    """One syndrome round with one ancilla per check, starting at tick t0.

    zchecks: list of (anc_id, [(slot, data_id), ...])  -> R anc | CX data->anc in its slots | M anc
    xchecks: list of (anc_id, [(slot, data_id), ...], mask or None) -> RX anc | CX anc->data | MX anc
    extra_cx: optional list of (slot, control, target) placed in the CX ticks (used for interleaved inner checks)
    data_reset: optional (op, [ids]) put in tick t0 (e.g. ('RX', data) for the first preparation round)
    Ticks: t0 resets, t0+1 .. t0+nslots CX slots, t0+nslots+1 measurements.  Returns
    (zrec, xrec, next_tick) with zrec/xrec lists of record handles in the order of the inputs.
    X-check measurements carry ('OUTX', mask) links when mask is given and x_links is True.
    """
    if nslots is None:
        nslots = 0
        for _, s in list(zchecks) + [(a, s) for a, s, _ in xchecks]:
            for k, _ in s:
                nslots = max(nslots, k)
        for k, _, _ in (extra_cx or []):
            nslots = max(nslots, k)
    zanc = [a for a, _ in zchecks]
    xanc = [a for a, _, _ in xchecks]
    tr = t0 if reset_tick is None else reset_tick      # main session: ancilla resets may be moved earlier
    if zanc:
        c.op(tr, 'R', zanc, noiseless=noiseless)
    if xanc:
        c.op(tr, 'RX', xanc, noiseless=noiseless)
    if data_reset is not None:
        opname, ids = data_reset
        c.op(t0, opname, list(ids), noiseless=noiseless)
    for k in range(1, nslots + 1):
        pairs = []
        for a, s in zchecks:
            for kk, q in s:
                if kk == k:
                    pairs += [q, a]
        for a, s, _ in xchecks:
            for kk, q in s:
                if kk == k:
                    pairs += [a, q]
        for kk, ctl, tgt in (extra_cx or []):
            if kk == k:
                pairs += [ctl, tgt]
        if pairs:
            c.op(t0 + k, 'CX', pairs, noiseless=noiseless)
    tm = t0 + nslots + 1
    zrec = list(c.op(tm, 'M', zanc, noiseless=noiseless)) if zanc else []
    xrec = []
    for a, _, mask in xchecks:
        if x_links and mask is not None:
            xrec += list(c.op(tm, 'MX', [a], link=('OUTX', list(mask)), noiseless=noiseless))
        else:
            xrec += list(c.op(tm, 'MX', [a], noiseless=noiseless))
    return zrec, xrec, tm + 1


def zchecks_of(code, which='Z', subset=None):
    """[(anc_id, [(slot, data_id)])] for the Z checks of an allocated code (Z-only schedule or full)."""
    sched = code['sched']['Z'] if which == 'Z' else code['sched']['full']['Z']
    ids = code['data_ids']
    idx = range(len(code['HZ'])) if subset is None else subset
    return [(code['zanc_ids'][a], [(k, ids[q]) for k, q in sched[a]]) for a in idx]


def xchecks_of(code, subset=None, masks=True):
    sched = code['sched']['full']['X']
    ids = code['data_ids']
    idx = range(len(code['HX'])) if subset is None else subset
    return [(code['xanc_ids'][a], [(k, ids[q]) for k, q in sched[a]], code['xmask'][a] if masks else None)
            for a in idx]


class DetTracker:
    """Keeps the last record of every check and emits difference detectors (spec Sec. 4.6 DET lines).

    chains[key] lists, in time order, one entry per record of that check: [detector id or -1, stage, mode] where
    mode is 'gauge' (first record, no detector: random in the real circuit), 'abs' (absolute detector, ideal 0) or
    'diff' (record xor previous record).  Post-processing rebuilds every record relative to the first one from
    these chains (gauge-invariant combinations such as MAJ(prep) xor a later record)."""

    def __init__(self, c):
        self.c = c
        self.last = {}
        self.dets = []          # (id, key, tags)
        self.chains = {}

    def update(self, key, rec, tags, mode='diff', kind='Q'):
        """mode 'diff': detector rec - last (none if no last), 'abs': detector rec alone, 'none': no detector,
        'diff_or_abs': diff if there is a last record, else abs."""
        prev = self.last.get(key)
        h = None
        m = None
        if mode == 'abs' or (mode == 'diff_or_abs' and prev is None):
            h = self.c.detector([(1, rec)], kind=kind, tags=tuple(tags))
            m = 'abs'
        elif mode in ('diff', 'diff_or_abs') and prev is not None:
            h = self.c.detector([(1, rec), (1, prev)], kind=kind, tags=tuple(tags))
            m = 'diff'
        else:
            m = 'gauge' if prev is None else 'skip'
        self.last[key] = rec
        stage = next((s for s in ('OPREP', 'CPREP', 'PASS', 'FINAL') if s in tags), '')
        self.chains.setdefault(key, []).append([-1 if h is None else int(h), stage, m])
        if h is not None:
            self.dets.append((h, key, tuple(tags)))
        return h

    def chains_json(self):
        return {'|'.join(str(x) for x in k): v for k, v in self.chains.items()}


# ---------------------------------------------------------------------------------------------------------------
# memory experiments (used for the stim distance checks and the decoder tests)

def memory_circuit(c, code, rounds, basis='Z', observables='all'):
    """d-round memory in builder ``c``: reset data in the basis, ``rounds`` full rounds of all checks (one ancilla
    each, schedule code['sched']['full']), final data measurement.  Detectors: first round only for the memory
    basis, then differences, final data-derived detectors.  Observables: every logical of the memory basis
    (for BB all six rows; observable index j = logical j)."""
    code = alloc(c, code)
    ids = code['data_ids']
    HX = np.array(code['HX']); HZ = np.array(code['HZ'])
    zc = zchecks_of(code, which='full')
    xc = xchecks_of(code, masks=False)
    tr = DetTracker(c)
    t = 0
    for rnd in range(rounds):
        zr, xr, t = emit_round(c, t, zchecks=zc, xchecks=xc, nslots=code['sched']['nfull'],
                               data_reset=(('R' if basis == 'Z' else 'RX'), ids) if rnd == 0 else None)
        for a, r in enumerate(zr):
            tr.update(('Z', a), r, ('ZS',), mode=('abs' if basis == 'Z' else 'none') if rnd == 0 else 'diff')
        for a, r in enumerate(xr):
            tr.update(('X', a), r, ('XS',), mode=('abs' if basis == 'X' else 'none') if rnd == 0 else 'diff')
    drec = c.op(t, 'M' if basis == 'Z' else 'MX', ids)
    H = HZ if basis == 'Z' else HX
    for a in range(len(H)):
        terms = [(1, drec[q]) for q in np.flatnonzero(H[a])] + [(1, tr.last[(basis, a)])]
        c.detector(terms, kind='Q', tags=(basis + 'S', 'FINAL'))
    if code['family'] == 'bb' and observables == 'all':
        d = json.load(open(BB42_JSON))
        logs = [d['zbar'][j]['columns'] if basis == 'Z' else d['xbar'][j]['columns'] for j in range(6)]
    else:
        logs = [np.flatnonzero(code['zL' if basis == 'Z' else 'xL']).tolist()]
    for j, supp in enumerate(logs):
        c.observable(j, [drec[q] for q in supp])
    return code, t + 1
