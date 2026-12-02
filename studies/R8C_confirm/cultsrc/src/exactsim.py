"""Exact simulator for Clifford+T circuits: stabilizer frame with a small dense magic register.

State: |Psi> = C (|psi>_R (x) |0>_rest), C a Clifford on n qubits stored as its inverse tableau
(rows: virtual images C^dag X_q C and C^dag Z_q C of the physical Paulis, bit packed, with sign bits),
R a list of k virtual qubits (the register), psi a dense complex vector of length 2^k.

* physical Clifford G:   C <- G C            (row operations on the inverse tableau)
* T^{+-1} on q:          P = C^dag Z_q C.  If P has an X part outside R, virtual CNOTs among non-register
                         qubits (they fix |0..0>) reduce it to one qubit j, j joins R (psi -> psi (x) |0>).
                         Then psi <- exp(-+ i pi/8 P_R) psi  (global phase dropped).
* measure Pauli M:       P = C^dag M C.  X part outside R -> outcome uniform, C <- C exp(pi/4 Q Z_j)
                         with Q = (-1)^m P.  Otherwise Born rule on psi with sign*P_R, project, and demote
                         one register qubit with register Cliffords U (psi <- U psi, C <- C U^dag).
* resets:                measurement followed by the Pauli that maps the outcome to |0> (|+>).

Conventions: a Pauli is (x bits, z bits, sign bit) and means (-1)^sign * prod_q P_q with
(x,z) = (1,0) X, (0,1) Z, (1,1) Y (Hermitian).  Products track a phase exponent mod 4.
"""
import math

import numpy as np
import numba as nb
from numba import njit

U64 = np.uint64
M1 = U64(0x5555555555555555)
M2 = U64(0x3333333333333333)
M4 = U64(0x0f0f0f0f0f0f0f0f)
H01 = U64(0x0101010101010101)


@njit(cache=True, inline='always')
def popcount(x):
    x = x - ((x >> U64(1)) & M1)
    x = (x & M2) + ((x >> U64(2)) & M2)
    x = (x + (x >> U64(4))) & M4
    return int((x * H01) >> U64(56))


@njit(cache=True)
def mul_phase(x1, z1, x2, z2):
    """Exponent e (mod 4) with P1 P2 = i^e P3 for Hermitian Paulis given by bit words."""
    e = 0
    for w in range(x1.shape[0]):
        a, b, c, d = x1[w], z1[w], x2[w], z2[w]
        X1 = a & ~b
        Y1 = a & b
        Z1 = ~a & b
        X2 = c & ~d
        Y2 = c & d
        Z2 = ~c & d
        plus = (X1 & Y2) | (Y1 & Z2) | (Z1 & X2)
        minus = (Y1 & X2) | (Z1 & Y2) | (X1 & Z2)
        e += popcount(plus) - popcount(minus)
    return e & 3


@njit(cache=True)
def anticommutes(x1, z1, x2, z2):
    p = 0
    for w in range(x1.shape[0]):
        p += popcount((x1[w] & z2[w]) ^ (z1[w] & x2[w]))
    return p & 1


@njit(cache=True, inline='always')
def getbit(arr, i):
    return int((arr[i >> 6] >> U64(i & 63)) & U64(1))


@njit(cache=True, inline='always')
def setbit(arr, i, v):
    m = U64(1) << U64(i & 63)
    if v:
        arr[i >> 6] |= m
    else:
        arr[i >> 6] &= ~m


@njit(cache=True, inline='always')
def flipbit(arr, i):
    arr[i >> 6] ^= U64(1) << U64(i & 63)


# ------------------------------------------------------------------------------------------------
# state container: tx, tz (2n, W) uint64, ts (2n,) int64 sign bits, reg (KMAX,), regpos (n,), regmask (W,),
# psi (2^KMAX,) complex128, k (int in meta[0]), kmax_seen meta[1]
# ------------------------------------------------------------------------------------------------
def new_state(n, KMAX=22):
    W = (n + 63) // 64
    tx = np.zeros((2 * n, W), dtype=np.uint64)
    tz = np.zeros((2 * n, W), dtype=np.uint64)
    for q in range(n):
        tx[2 * q, q >> 6] |= np.uint64(1) << np.uint64(q & 63)
        tz[2 * q + 1, q >> 6] |= np.uint64(1) << np.uint64(q & 63)
    ts = np.zeros(2 * n, dtype=np.int64)
    reg = np.full(KMAX, -1, dtype=np.int64)
    regpos = np.full(n, -1, dtype=np.int64)
    regmask = np.zeros(W, dtype=np.uint64)
    psi = np.zeros(1 << KMAX, dtype=np.complex128)
    psi[0] = 1.0
    meta = np.zeros(4, dtype=np.int64)  # k, kmax_seen, n, KMAX
    meta[2] = n
    meta[3] = KMAX
    return [tx, tz, ts, reg, regpos, regmask, psi, meta]


@njit(cache=True)
def row_mul_into(tx, tz, ts, dst, src):
    """row dst <- row dst * row src (rows must commute)."""
    e = mul_phase(tx[dst], tz[dst], tx[src], tz[src])
    # (-1)^sd P_d (-1)^ss P_s = (-1)^(sd+ss) i^e P
    assert e % 2 == 0
    ts[dst] = (ts[dst] + ts[src] + e // 2) & 1
    for w in range(tx.shape[1]):
        tx[dst, w] ^= tx[src, w]
        tz[dst, w] ^= tz[src, w]


# ---------------------------------------- physical gates ---------------------------------------
@njit(cache=True)
def g_cx(tx, tz, ts, c, t):
    row_mul_into(tx, tz, ts, 2 * c, 2 * t)          # X_c -> X_c X_t
    row_mul_into(tx, tz, ts, 2 * t + 1, 2 * c + 1)  # Z_t -> Z_c Z_t


@njit(cache=True)
def g_cz(tx, tz, ts, a, b):
    row_mul_into(tx, tz, ts, 2 * a, 2 * b + 1)      # X_a -> X_a Z_b
    row_mul_into(tx, tz, ts, 2 * b, 2 * a + 1)      # X_b -> Z_a X_b


@njit(cache=True)
def g_1q(tx, tz, ts, q, code, tmpx, tmpz):
    """Single-qubit Clifford G.  code = (xp, xsign, zp, zsign): G^dag X G = (-1)^xsign P[xp], same for Z,
    with P[1]=X, P[2]=Y, P[3]=Z."""
    xp, xsg, zp, zsg = code[0], code[1], code[2], code[3]
    W = tx.shape[1]
    rx, rz = 2 * q, 2 * q + 1
    # old rows: 0 = X, 1 = Z, 2 = Y = i X Z
    for w in range(W):
        tmpx[0, w] = tx[rx, w]
        tmpz[0, w] = tz[rx, w]
        tmpx[1, w] = tx[rz, w]
        tmpz[1, w] = tz[rz, w]
        tmpx[2, w] = tx[rx, w] ^ tx[rz, w]
        tmpz[2, w] = tz[rx, w] ^ tz[rz, w]
    sX, sZ = ts[rx], ts[rz]
    e = mul_phase(tx[rx], tz[rx], tx[rz], tz[rz])     # X Z = i^e Y'  (e odd)
    # Y = i X Z = i^(e+1) Y' -> sign bit of Y = sX + sZ + (e+1)/2
    sY = (sX + sZ + (e + 1) // 2) & 1
    src = np.empty(4, dtype=np.int64)
    src[1] = 0
    src[3] = 1
    src[2] = 2
    sgn = np.empty(4, dtype=np.int64)
    sgn[1] = sX
    sgn[3] = sZ
    sgn[2] = sY
    for w in range(W):
        tx[rx, w] = tmpx[src[xp], w]
        tz[rx, w] = tmpz[src[xp], w]
        tx[rz, w] = tmpx[src[zp], w]
        tz[rz, w] = tmpz[src[zp], w]
    ts[rx] = (sgn[xp] + xsg) & 1
    ts[rz] = (sgn[zp] + zsg) & 1


# ------------------------------------- virtual (column) gates ----------------------------------
@njit(cache=True)
def v_cnot(tx, tz, ts, c, t):
    """Conjugate every row by CNOT(c -> t) acting on virtual qubits."""
    wc, bc = c >> 6, U64(c & 63)
    wt, bt = t >> 6, U64(t & 63)
    for r in range(tx.shape[0]):
        xc = (tx[r, wc] >> bc) & U64(1)
        zc = (tz[r, wc] >> bc) & U64(1)
        xt = (tx[r, wt] >> bt) & U64(1)
        zt = (tz[r, wt] >> bt) & U64(1)
        if xc & zt & (xt ^ zc ^ U64(1)):
            ts[r] ^= 1
        if xc:
            tx[r, wt] ^= U64(1) << bt
        if zt:
            tz[r, wc] ^= U64(1) << bc


@njit(cache=True)
def v_cz(tx, tz, ts, a, b):
    wa, ba = a >> 6, U64(a & 63)
    wb, bb = b >> 6, U64(b & 63)
    for r in range(tx.shape[0]):
        xa = (tx[r, wa] >> ba) & U64(1)
        za = (tz[r, wa] >> ba) & U64(1)
        xb = (tx[r, wb] >> bb) & U64(1)
        zb = (tz[r, wb] >> bb) & U64(1)
        if xa & xb & (za ^ zb):
            ts[r] ^= 1
        if xb:
            tz[r, wa] ^= U64(1) << ba
        if xa:
            tz[r, wb] ^= U64(1) << bb


@njit(cache=True)
def v_h(tx, tz, ts, j):
    w, b = j >> 6, U64(j & 63)
    for r in range(tx.shape[0]):
        x = (tx[r, w] >> b) & U64(1)
        z = (tz[r, w] >> b) & U64(1)
        if x & z:
            ts[r] ^= 1
        if x != z:
            tx[r, w] ^= U64(1) << b
            tz[r, w] ^= U64(1) << b


@njit(cache=True)
def v_sdag(tx, tz, ts, j):
    """Conjugation P -> S^dag P S:  X -> -Y, Y -> X."""
    w, b = j >> 6, U64(j & 63)
    for r in range(tx.shape[0]):
        x = (tx[r, w] >> b) & U64(1)
        z = (tz[r, w] >> b) & U64(1)
        if x & (z ^ U64(1)):
            ts[r] ^= 1
        if x:
            tz[r, w] ^= U64(1) << b


@njit(cache=True)
def v_x(tx, tz, ts, j):
    w, b = j >> 6, U64(j & 63)
    for r in range(tx.shape[0]):
        if (tz[r, w] >> b) & U64(1):
            ts[r] ^= 1


# single Pauli (not a tableau row) conjugation helpers, operating on (px, pz, psgn[0])
@njit(cache=True)
def p_cnot(px, pz, ps, c, t):
    xc = getbit(px, c)
    zc = getbit(pz, c)
    xt = getbit(px, t)
    zt = getbit(pz, t)
    if xc & zt & (xt ^ zc ^ 1):
        ps[0] ^= 1
    if xc:
        flipbit(px, t)
    if zt:
        flipbit(pz, c)


@njit(cache=True)
def p_cz(px, pz, ps, a, b):
    xa = getbit(px, a)
    za = getbit(pz, a)
    xb = getbit(px, b)
    zb = getbit(pz, b)
    if xa & xb & (za ^ zb):
        ps[0] ^= 1
    if xb:
        flipbit(pz, a)
    if xa:
        flipbit(pz, b)


@njit(cache=True)
def p_h(px, pz, ps, j):
    x = getbit(px, j)
    z = getbit(pz, j)
    if x & z:
        ps[0] ^= 1
    if x != z:
        flipbit(px, j)
        flipbit(pz, j)


@njit(cache=True)
def p_sdag(px, pz, ps, j):
    x = getbit(px, j)
    z = getbit(pz, j)
    if x & (z ^ 1):
        ps[0] ^= 1
    if x:
        flipbit(pz, j)


@njit(cache=True)
def p_x(px, pz, ps, j):
    if getbit(pz, j):
        ps[0] ^= 1


# ------------------------------------- register (dense) gates ---------------------------------
@njit(cache=True)
def psi_cnot(psi, k, pc, pt):
    mc = 1 << pc
    mt = 1 << pt
    for i in range(1 << k):
        if (i & mc) and not (i & mt):
            j = i | mt
            a = psi[i]
            psi[i] = psi[j]
            psi[j] = a


@njit(cache=True)
def psi_cz(psi, k, pa, pb):
    m = (1 << pa) | (1 << pb)
    for i in range(1 << k):
        if (i & m) == m:
            psi[i] = -psi[i]


@njit(cache=True)
def psi_h(psi, k, p):
    m = 1 << p
    s = 1.0 / math.sqrt(2.0)
    for i in range(1 << k):
        if not (i & m):
            j = i | m
            a = psi[i]
            b = psi[j]
            psi[i] = (a + b) * s
            psi[j] = (a - b) * s


@njit(cache=True)
def psi_sdag(psi, k, p):
    m = 1 << p
    for i in range(1 << k):
        if i & m:
            psi[i] = psi[i] * (-1j)


@njit(cache=True)
def psi_x(psi, k, p):
    m = 1 << p
    for i in range(1 << k):
        if not (i & m):
            j = i | m
            a = psi[i]
            psi[i] = psi[j]
            psi[j] = a


@njit(cache=True)
def apply_pauli_reg(psi, out, k, xm, zm, ny):
    """out = P_R psi with P_R = i^ny X^xm Z^zm (register bit masks)."""
    ph = 1.0 + 0j
    r = ny & 3
    if r == 1:
        ph = 1j
    elif r == 2:
        ph = -1.0 + 0j
    elif r == 3:
        ph = -1j
    for i in range(1 << k):
        v = psi[i] * ph
        if popcount(U64(i & zm)) & 1:
            v = -v
        out[i ^ xm] = v


# ------------------------------------- register bookkeeping -----------------------------------
@njit(cache=True)
def reg_masks(px, pz, reg, k):
    xm = 0
    zm = 0
    ny = 0
    for i in range(k):
        v = reg[i]
        x = getbit(px, v)
        z = getbit(pz, v)
        if x:
            xm |= 1 << i
        if z:
            zm |= 1 << i
        if x & z:
            ny += 1
    return xm, zm, ny


@njit(cache=True)
def x_outside_reg(px, regmask):
    for w in range(px.shape[0]):
        if px[w] & ~regmask[w]:
            return True
    return False


@njit(cache=True)
def first_x_outside_reg(px, regmask):
    for w in range(px.shape[0]):
        v = px[w] & ~regmask[w]
        if v:
            b = 0
            while not ((v >> U64(b)) & U64(1)):
                b += 1
            return w * 64 + b
    return -1


@njit(cache=True)
def promote(tx, tz, ts, reg, regpos, regmask, psi, meta, row):
    """Make the X part of tableau row `row` outside the register a single qubit j and add j to R."""
    W = tx.shape[1]
    j = first_x_outside_reg(tx[row], regmask)
    # targets: other non-register qubits with x bit set in the row
    for w in range(W):
        v = tx[row, w] & ~regmask[w]
        while v:
            b = 0
            while not ((v >> U64(b)) & U64(1)):
                b += 1
            l = w * 64 + b
            v &= ~(U64(1) << U64(b))
            if l != j:
                v_cnot(tx, tz, ts, j, l)
    k = meta[0]
    assert k < meta[3]
    # psi (x) |0>_j : new top bit is zero
    for i in range(1 << k):
        psi[i + (1 << k)] = 0.0
    reg[k] = j
    regpos[j] = k
    setbit(regmask, j, 1)
    meta[0] = k + 1
    if meta[0] > meta[1]:
        meta[1] = meta[0]


@njit(cache=True)
def demote(tx, tz, ts, reg, regpos, regmask, psi, meta, qx, qz, qs):
    """psi is a +1 eigenstate of the register Pauli Q = (-1)^qs (qx, qz) (virtual bit arrays).

    Apply register Cliffords mapping Q to +Z_r, then remove r from the register."""
    k = meta[0]
    # register positions with x / z bits
    xpos = -1
    for i in range(k):
        if getbit(qx, reg[i]):
            xpos = i
            break
    ps = np.zeros(1, dtype=np.int64)
    ps[0] = qs
    if xpos >= 0:
        r = xpos
        vr = reg[r]
        for i in range(k):
            if i != r and getbit(qx, reg[i]):
                vi = reg[i]
                v_cnot(tx, tz, ts, vr, vi)
                p_cnot(qx, qz, ps, vr, vi)
                psi_cnot(psi, k, r, i)
        if getbit(qz, vr):
            v_sdag(tx, tz, ts, vr)
            p_sdag(qx, qz, ps, vr)
            psi_sdag(psi, k, r)
        for i in range(k):
            if i != r and getbit(qz, reg[i]):
                vi = reg[i]
                v_cz(tx, tz, ts, vr, vi)
                p_cz(qx, qz, ps, vr, vi)
                psi_cz(psi, k, r, i)
        v_h(tx, tz, ts, vr)
        p_h(qx, qz, ps, vr)
        psi_h(psi, k, r)
    else:
        r = -1
        for i in range(k):
            if getbit(qz, reg[i]):
                r = i
                break
        assert r >= 0
        vr = reg[r]
        for i in range(k):
            if i != r and getbit(qz, reg[i]):
                vi = reg[i]
                v_cnot(tx, tz, ts, vi, vr)
                p_cnot(qx, qz, ps, vi, vr)
                psi_cnot(psi, k, i, r)
    vr = reg[r]
    if ps[0]:
        v_x(tx, tz, ts, vr)
        p_x(qx, qz, ps, vr)
        psi_x(psi, k, r)
    # now Q = +Z_r and psi has bit r = 0; compress
    m = 1 << r
    lo = m - 1
    for i in range(1 << (k - 1)):
        src = (i & lo) | ((i & ~lo) << 1)
        psi[i] = psi[src]
    for i in range(r, k - 1):
        reg[i] = reg[i + 1]
        regpos[reg[i]] = i
    reg[k - 1] = -1
    regpos[vr] = -1
    setbit(regmask, vr, 0)
    meta[0] = k - 1


# ------------------------------------------ measurement ----------------------------------------
@njit(cache=True)
def pauli_image(tx, tz, ts, plist_p, plist_q, start, length, px, pz):
    """Virtual image of the physical Pauli product (pauli codes 1=X,2=Y,3=Z on qubits).  Returns sign bit."""
    W = tx.shape[1]
    for w in range(W):
        px[w] = U64(0)
        pz[w] = U64(0)
    ph = 0  # phase exponent mod 4 of accumulated product
    for t in range(start, start + length):
        p = plist_p[t]
        q = plist_q[t]
        if p == 1 or p == 2:
            r = 2 * q
            ph += 2 * ts[r] + mul_phase(px, pz, tx[r], tz[r])
            for w in range(W):
                px[w] ^= tx[r, w]
                pz[w] ^= tz[r, w]
        if p == 3 or p == 2:
            r = 2 * q + 1
            ph += 2 * ts[r] + mul_phase(px, pz, tx[r], tz[r])
            for w in range(W):
                px[w] ^= tx[r, w]
                pz[w] ^= tz[r, w]
        if p == 2:
            ph += 1  # Y = i X Z
    ph &= 3
    assert ph % 2 == 0
    return ph // 2


@njit(cache=True)
def collapse_random(tx, tz, ts, px, pz, psg, j, gx, gz):
    """Apply C <- C exp(pi/4 Q Z_j) with Q = (-1)^psg (px, pz); Q anticommutes with Z_j."""
    W = tx.shape[1]
    for w in range(W):
        gx[w] = px[w]
        gz[w] = pz[w]
    # G = Q Z_j = (-1)^psg i^e H0, H0 = (px, pz ^ e_j)
    zj = np.zeros(W, dtype=np.uint64)
    setbit(zj, j, 1)
    zx = np.zeros(W, dtype=np.uint64)
    e = mul_phase(px, pz, zx, zj)
    flipbit(gz, j)
    gph = (2 * psg + e) & 3          # G = i^gph H0
    for r in range(tx.shape[0]):
        if anticommutes(tx[r], tz[r], gx, gz):
            # R' = R G = (-1)^sR H_R i^gph H0 = (-1)^sR i^(gph + mul(H_R,H0)) H'
            f = mul_phase(tx[r], tz[r], gx, gz)
            tot = (2 * ts[r] + gph + f) & 3
            assert tot % 2 == 0
            ts[r] = tot // 2
            for w in range(W):
                tx[r, w] ^= gx[w]
                tz[r, w] ^= gz[w]


@njit(cache=True)
def measure(tx, tz, ts, reg, regpos, regmask, psi, buf, meta, plist_p, plist_q, start, length,
            px, pz, gx, gz, rnd, forced, probs_out):
    """Measure a physical Pauli product.  rnd in [0,1) chooses the outcome; forced >= 0 forces it.

    Returns outcome (0/1); probs_out[0] = probability of the returned outcome (-1 if forced impossible)."""
    s = pauli_image(tx, tz, ts, plist_p, plist_q, start, length, px, pz)
    if x_outside_reg(px, regmask):
        if forced >= 0:
            m = forced
        else:
            m = 1 if rnd < 0.5 else 0
        probs_out[0] = 0.5
        j = first_x_outside_reg(px, regmask)
        collapse_random(tx, tz, ts, px, pz, (s + m) & 1, j, gx, gz)
        return m
    k = meta[0]
    xm, zm, ny = reg_masks(px, pz, reg, k)
    if xm == 0 and zm == 0:
        m = s
        if forced >= 0 and forced != m:
            probs_out[0] = -1.0
            return forced
        probs_out[0] = 1.0
        return m
    # Born rule with operator (-1)^s P_R
    apply_pauli_reg(psi, buf, k, xm, zm, ny)
    ev = 0.0
    for i in range(1 << k):
        ev += (psi[i].conjugate() * buf[i]).real
    if s:
        ev = -ev
    p0 = 0.5 * (1.0 + ev)
    if p0 < 0.0:
        p0 = 0.0
    if p0 > 1.0:
        p0 = 1.0
    if forced >= 0:
        m = forced
    else:
        m = 0 if rnd < p0 else 1
    pm = p0 if m == 0 else 1.0 - p0
    probs_out[0] = pm
    if pm < 1e-14:
        probs_out[0] = -1.0
        return m
    sg = 1.0 if ((s + m) & 1) == 0 else -1.0
    nrm = 0.0
    for i in range(1 << k):
        v = 0.5 * (psi[i] + sg * buf[i])
        psi[i] = v
        nrm += v.real * v.real + v.imag * v.imag
    nrm = 1.0 / math.sqrt(nrm)
    for i in range(1 << k):
        psi[i] *= nrm
    # demote with Q = (-1)^(s+m) P restricted to the register (z bits outside R act as +1 on |0>)
    W = tx.shape[1]
    for w in range(W):
        gx[w] = px[w] & regmask[w]
        gz[w] = pz[w] & regmask[w]
    demote(tx, tz, ts, reg, regpos, regmask, psi, meta, gx, gz, (s + m) & 1)
    return m


@njit(cache=True)
def expectation(tx, tz, ts, reg, regmask, psi, buf, meta, plist_p, plist_q, start, length, px, pz, extra_ph):
    """<Psi| i^extra_ph * P |Psi> for the physical Pauli product (must be Hermitian overall)."""
    W = tx.shape[1]
    for w in range(W):
        px[w] = U64(0)
        pz[w] = U64(0)
    ph = extra_ph
    for t in range(start, start + length):
        p = plist_p[t]
        q = plist_q[t]
        if p == 1 or p == 2:
            r = 2 * q
            ph += 2 * ts[r] + mul_phase(px, pz, tx[r], tz[r])
            for w in range(W):
                px[w] ^= tx[r, w]
                pz[w] ^= tz[r, w]
        if p == 3 or p == 2:
            r = 2 * q + 1
            ph += 2 * ts[r] + mul_phase(px, pz, tx[r], tz[r])
            for w in range(W):
                px[w] ^= tx[r, w]
                pz[w] ^= tz[r, w]
        if p == 2:
            ph += 1
    ph &= 3
    assert ph % 2 == 0
    if x_outside_reg(px, regmask):
        return 0.0
    k = meta[0]
    xm, zm, ny = reg_masks(px, pz, reg, k)
    apply_pauli_reg(psi, buf, k, xm, zm, ny)
    ev = 0.0
    for i in range(1 << k):
        ev += (psi[i].conjugate() * buf[i]).real
    if ph == 2:
        ev = -ev
    return ev


@njit(cache=True)
def apply_t(tx, tz, ts, reg, regpos, regmask, psi, buf, meta, q, theta):
    """psi <- exp(-i theta Z_q) acting on |Psi>  (T = exp(-i pi/8 Z) up to phase, theta = +-pi/8)."""
    row = 2 * q + 1
    if x_outside_reg(tx[row], regmask):
        promote(tx, tz, ts, reg, regpos, regmask, psi, meta, row)
    k = meta[0]
    xm, zm, ny = reg_masks(tx[row], tz[row], reg, k)
    apply_pauli_reg(psi, buf, k, xm, zm, ny)
    c = math.cos(theta)
    s = math.sin(theta)
    if ts[row]:
        s = -s
    for i in range(1 << k):
        psi[i] = c * psi[i] - 1j * s * buf[i]


# ------------------------------------------- programs ------------------------------------------
# opcodes
OP_1Q, OP_CX, OP_CZ, OP_T, OP_MEAS, OP_RZ, OP_RX, OP_SKIPREC, OP_PAULI = 0, 1, 2, 3, 4, 5, 6, 7, 8


@njit(cache=True)
def run_program(n, KMAX, ops, codes, plist_p, plist_q, tflip, chk_ptr, chk_det, det_ptr, det_rec, fdet,
                seed, forced, rec_out, prob_out, final_ops, final_ph, final_out, stop_on_reject, fb_ptr, fb_rec, fb_c):
    """Run a compiled program.

    ops: (L, 5) int64 rows (opcode, a, b, c, d).
      OP_1Q    a=q, b=gate code index
      OP_CX/CZ a, b qubits
      OP_T     a=q, b=T location, c=base sign (+1 T, -1 T_DAG); flipped if tflip[b]; d >= 0 makes it a
               classically controlled T: the orientation is also flipped when
               fb_c[d] xor parity(rec_out[fb_rec[fb_ptr[d]:fb_ptr[d+1]]]) = 1 (the Pauli X frame on that qubit,
               needed for the d1=5 check); d = -1: plain T
      OP_MEAS  a=start in plist, b=length, c=record index
      OP_RZ/RX a=q, b=start in plist (single Z / X), c=record slot or -1 (no record)
      OP_SKIPREC c=record index (record set to 0, nothing measured)
      OP_PAULI a=q, b=pauli code (1 X, 2 Y, 3 Z)  (fault insertion, for validation)
    chk_ptr/chk_det: CSR, for each record index the postselected detectors whose last record it is.
    det_ptr/det_rec: CSR records of every detector.  fdet: frame flips of detectors (int8).
    forced: int8 per record (-1 = sample).  rec_out: outcomes.  prob_out: probability of each outcome.
    final_ops: (F, 2) (start, length) Pauli products whose expectations go to final_out (with phases final_ph).
    Returns (status, kmax): status 1 = completed, 0 = a postselected detector fired (early stop),
    -1 = forced outcome impossible.
    """
    np.random.seed(seed)
    W = (n + 63) // 64
    tx = np.zeros((2 * n, W), dtype=np.uint64)
    tz = np.zeros((2 * n, W), dtype=np.uint64)
    for q in range(n):
        tx[2 * q, q >> 6] |= U64(1) << U64(q & 63)
        tz[2 * q + 1, q >> 6] |= U64(1) << U64(q & 63)
    ts = np.zeros(2 * n, dtype=np.int64)
    reg = np.full(KMAX, -1, dtype=np.int64)
    regpos = np.full(n, -1, dtype=np.int64)
    regmask = np.zeros(W, dtype=np.uint64)
    psi = np.zeros(1 << KMAX, dtype=np.complex128)
    buf = np.zeros(1 << KMAX, dtype=np.complex128)
    psi[0] = 1.0
    meta = np.zeros(4, dtype=np.int64)
    meta[2] = n
    meta[3] = KMAX
    px = np.zeros(W, dtype=np.uint64)
    pz = np.zeros(W, dtype=np.uint64)
    gx = np.zeros(W, dtype=np.uint64)
    gz = np.zeros(W, dtype=np.uint64)
    tmpx = np.zeros((3, W), dtype=np.uint64)
    tmpz = np.zeros((3, W), dtype=np.uint64)
    pr = np.zeros(1, dtype=np.float64)
    status = 1
    for i in range(ops.shape[0]):
        op = ops[i, 0]
        a = ops[i, 1]
        b = ops[i, 2]
        c = ops[i, 3]
        if op == OP_1Q:
            g_1q(tx, tz, ts, a, codes[b], tmpx, tmpz)
        elif op == OP_CX:
            g_cx(tx, tz, ts, a, b)
        elif op == OP_CZ:
            g_cz(tx, tz, ts, a, b)
        elif op == OP_PAULI:
            if b == 1 or b == 2:
                ts[2 * a + 1] ^= 1
            if b == 3 or b == 2:
                ts[2 * a] ^= 1
        elif op == OP_T:
            sgn = c
            if tflip[b]:
                sgn = -sgn
            dd = ops[i, 4]
            if dd >= 0:
                fb = fb_c[dd]
                for u in range(fb_ptr[dd], fb_ptr[dd + 1]):
                    fb ^= rec_out[fb_rec[u]]
                if fb & 1:
                    sgn = -sgn
            apply_t(tx, tz, ts, reg, regpos, regmask, psi, buf, meta, a, sgn * math.pi / 8)
        elif op == OP_MEAS or op == OP_RZ or op == OP_RX:
            if op == OP_MEAS:
                start, length, ri = a, b, c
            else:
                start, length, ri = b, 1, c
            f = -1
            if ri >= 0:
                f = forced[ri]
            m = measure(tx, tz, ts, reg, regpos, regmask, psi, buf, meta, plist_p, plist_q, start, length,
                        px, pz, gx, gz, np.random.random(), f, pr)
            if pr[0] < 0:
                return -1, meta[1]
            if op == OP_RZ and m == 1:
                ts[2 * a + 1] ^= 1          # physical X: Z row sign flips
            if op == OP_RX and m == 1:
                ts[2 * a] ^= 1              # physical Z: X row sign flips
            if ri >= 0:
                rec_out[ri] = m
                prob_out[ri] = pr[0]
                for t in range(chk_ptr[ri], chk_ptr[ri + 1]):
                    d = chk_det[t]
                    par = fdet[d]
                    for u in range(det_ptr[d], det_ptr[d + 1]):
                        par ^= rec_out[det_rec[u]]
                    if par:
                        status = 0
                        if stop_on_reject:
                            return 0, meta[1]
        elif op == OP_SKIPREC:
            rec_out[c] = 0
            prob_out[c] = 1.0
    for f in range(final_ops.shape[0]):
        final_out[f] = expectation(tx, tz, ts, reg, regmask, psi, buf, meta, plist_p, plist_q,
                                   final_ops[f, 0], final_ops[f, 1], px, pz, final_ph[f])
    return status, meta[1]
