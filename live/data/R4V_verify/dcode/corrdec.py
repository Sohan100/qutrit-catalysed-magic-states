"""Correlated (X-Z) reweighting on top of the production LiftGap2 decoders (D_outer).

For a sector A with min-weight solution E_A (recovered from the pairing program and the shortest paths of the lifted
graph), the joint DEM gives the conditional probability of each sector-B mechanism given each mechanism of E_A (the Y
parts of the depolarizing channels).  Sector B is then decoded again with these partner mechanisms added to its lifted
graph: exact minimum weights per class through an overlay of the partner edges on the base all-pairs distances, and the
posterior sums through a Woodbury update of the walk-sum inverse.  Hyper elements and catalyst-transient extras are
used as in production (their graph completions see the modified distances); the vacuum sums are kept.
"""
import math
import numpy as np
import numba
from scipy.sparse import csr_matrix
from scipy.sparse.csgraph import dijkstra

INF = 1e300


@numba.njit(cache=True)
def pair_dp_bt(idx, Dp, DB, C, s_t):
    """min-weight pairing of fired nodes idx with parity target s_t, with up to two free cycles; returns
    (value, pairs (n,3): node i, node j or -1 (boundary), sheet t; cycles used (2,))"""
    n = len(idx)
    full = (1 << n) - 1
    f = np.full(((1 << n), 4), INF)
    cj = np.full(((1 << n), 4), -2, dtype=np.int64)
    ct = np.zeros(((1 << n), 4), dtype=np.int64)
    cs = np.zeros(((1 << n), 4), dtype=np.int64)
    cm = np.zeros(((1 << n), 4), dtype=np.int64)
    f[0, 0] = 0.0
    for mask in range(full + 1):
        if mask == full:
            continue
        i = 0
        while (mask >> i) & 1:
            i += 1
        ui = idx[i]
        m1 = mask | (1 << i)
        for s in range(4):
            fs = f[mask, s]
            if fs >= INF:
                continue
            for t in range(4):
                w = fs + DB[ui, t]
                if w < f[m1, s ^ t]:
                    f[m1, s ^ t] = w
                    cj[m1, s ^ t] = -1
                    ct[m1, s ^ t] = t
                    cs[m1, s ^ t] = s
                    cm[m1, s ^ t] = mask
            for j in range(i + 1, n):
                if (mask >> j) & 1:
                    continue
                m2 = m1 | (1 << j)
                for t in range(4):
                    w = fs + Dp[ui, idx[j], t]
                    if w < f[m2, s ^ t]:
                        f[m2, s ^ t] = w
                        cj[m2, s ^ t] = j
                        ct[m2, s ^ t] = t
                        cs[m2, s ^ t] = s
                        cm[m2, s ^ t] = mask
    best = f[full, s_t]
    c1 = 0
    c2 = 0
    for c in range(1, 4):
        w = f[full, s_t ^ c] + C[c]
        if w < best:
            best = w
            c1 = c
            c2 = 0
    for c in range(1, 4):
        for d in range(c + 1, 4):
            w = f[full, s_t ^ c ^ d] + C[c] + C[d]
            if w < best:
                best = w
                c1 = c
                c2 = d
    pairs = np.zeros((n + 1, 3), dtype=np.int64)
    npairs = 0
    mask = full
    s = s_t ^ c1 ^ c2
    if best >= INF:
        return best, pairs[:0], np.array([c1, c2])
    while mask:
        j = cj[mask, s]
        t = ct[mask, s]
        pm = cm[mask, s]
        sp = cs[mask, s]
        i = 0
        while (pm >> i) & 1:
            i += 1
        pairs[npairs, 0] = idx[i]
        pairs[npairs, 1] = idx[j] if j >= 0 else -1
        pairs[npairs, 2] = t
        npairs += 1
        mask = pm
        s = sp
    return best, pairs[:npairs], np.array([c1, c2])


@numba.njit(cache=True)
def floyd(M):
    n = M.shape[0]
    for k in range(n):
        for i in range(n):
            mik = M[i, k]
            if mik >= INF:
                continue
            for j in range(n):
                w = mik + M[k, j]
                if w < M[i, j]:
                    M[i, j] = w


@numba.njit(cache=True)
def overlay_update(U, Dfull, Tn, DT, Dp_out, DB_out, nr):
    """U: regular nodes needing new distances; Tn: overlay terminal lifted nodes (node*4+sheet, node may be nr = B);
    DT: closure among the terminals (|Tn| x |Tn|).  Writes Dp_out[u, v, s] and DB_out[u, s] for u, v in U."""
    nT = len(Tn)
    nU = len(U)
    # L[x, sx, b] = min_a d((x,sx) -> a) + DT[a, b] ; by sheet symmetry only sx = 0 is needed
    L = np.full((nU, nT), INF)
    for ix in range(nU):
        x = U[ix]
        for a in range(nT):
            va = Tn[a] >> 2
            sa = Tn[a] & 3
            dxa = Dfull[x, va, sa]
            if dxa >= INF:
                continue
            for b in range(nT):
                w = dxa + DT[a, b]
                if w < L[ix, b]:
                    L[ix, b] = w
    for ix in range(nU):
        x = U[ix]
        for iy in range(nU):
            y = U[iy]
            for s in range(4):
                best = Dp_out[x, y, s]
                for b in range(nT):
                    vb = Tn[b] >> 2
                    sb = Tn[b] & 3
                    w = L[ix, b] + Dfull[vb, y, sb ^ s]
                    if w < best:
                        best = w
                Dp_out[x, y, s] = best
        for s in range(4):
            best = DB_out[x, s]
            for b in range(nT):
                vb = Tn[b] >> 2
                sb = Tn[b] & 3
                w = L[ix, b] + Dfull[vb, nr, sb ^ s]
                if w < best:
                    best = w
            DB_out[x, s] = best


class SectorGraph:
    """Base lifted graph of a production LiftGap2 instance: all-pairs distances with predecessors (for solution
    recovery), the key of every lifted edge, and the full walk-sum inverse (for Woodbury updates)."""

    def __init__(self, lg):
        self.lg = lg
        nr = lg.nr
        self.nr = nr
        B = nr
        wmin, kmin = {}, {}
        for key, p in lg.mech.items():
            ds, o, l = key
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            w = math.log((1 - p) / p)
            t = 2 * o + l
            if len(ds) == 0:
                continue
            u, v = (ds[0], ds[1]) if len(ds) == 2 else (ds[0], B)
            for s in range(4):
                a, b = 4 * u + s, 4 * v + (s ^ t)
                for x, y in ((a, b), (b, a)):
                    if w < wmin.get((x, y), INF):
                        wmin[(x, y)] = w
                        kmin[(x, y)] = key
        self.kmin = kmin
        rows = np.array([k[0] for k in wmin], dtype=np.int64)
        cols = np.array([k[1] for k in wmin], dtype=np.int64)
        data = np.array(list(wmin.values()))
        N = 4 * (nr + 1)
        G = csr_matrix((data, (rows, cols)), shape=(N, N))
        dist, pred = dijkstra(G, directed=True, indices=4 * np.arange(nr + 1), return_predecessors=True)
        dist = np.where(np.isfinite(dist), dist, INF)
        self.Dfull = np.ascontiguousarray(dist.reshape(nr + 1, nr + 1, 4))
        self.pred = pred
        assert np.allclose(np.minimum(self.Dfull[:nr, :nr, :], 1e250), np.minimum(lg.Dp, 1e250))
        # soft: walk-sum inverse over the non-boundary lifted nodes and the boundary block of A
        if lg._soft is None:
            lg._soft_setup()
        nb = 4 * nr
        A = np.zeros((N, N))
        for (ds, o, l), p in lg.mech.items():
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            x = p / (1 - p)
            t = 2 * o + l
            if len(ds) == 0:
                continue
            u, v = (ds[0], ds[1]) if len(ds) == 2 else (ds[0], nr)
            for s_ in range(4):
                a, b = 4 * u + s_, 4 * v + (s_ ^ t)
                A[a, b] += x
                A[b, a] += x
        self.A = A
        self.Gn = np.linalg.inv(np.eye(nb) - A[:nb, :nb])
        self.AB = A[:nb, nb:].copy()
        assert np.allclose(self.Gn[4 * np.arange(nr)].reshape(nr, nr, 4), lg.Gp, rtol=1e-6, atol=1e-12)
        # nodes of hyper elements
        hn = set()
        for i in range(len(lg.Hw)):
            hn.update(int(x) for x in lg.Hdet[i, :lg.Hlen[i]])
        self.hnodes = np.array(sorted(hn), dtype=np.int64)

    def path_keys(self, u, v, t):
        """keys of the lifted shortest path (u,0) -> (v,t) (v = nr for the boundary)"""
        src = u
        tgt = 4 * v + t
        out = []
        cur = tgt
        guard = 0
        while cur != 4 * u:
            pr = self.pred[src, cur]
            if pr < 0:
                return None
            out.append(self.kmin[(pr, cur)])
            cur = pr
            guard += 1
            if guard > 10000:
                return None
        return out

    def recover(self, srow, cls, extras=()):
        """min-weight solution keys for class cls (observable value) of syndrome row srow (regular nodes + lambda);
        returns (weight, keys or None)"""
        lg = self.lg
        nr = self.nr
        idx0 = np.flatnonzero(srow[:nr]).astype(np.int64)
        lam_obs = int(srow[nr]) if len(srow) > nr else 0
        s_t = 2 * cls + lam_obs
        if len(idx0) > lg.maxn:
            return INF, None
        cands = []     # (value, idx, extra key list)
        v, pairs, cyc = pair_dp_bt(idx0, lg.Dp, lg.DB, lg.C, s_t)
        cands.append((v, idx0, pairs, []))
        for h in range(len(lg.Hw)):
            d = lg.Hdet[h, :lg.Hlen[h]]
            if not np.isin(d, idx0).any():
                continue
            s2 = np.array(sorted(set(idx0.tolist()) ^ set(d.tolist())), dtype=np.int64)
            if len(s2) > lg.maxn:
                continue
            v2, p2, c2 = pair_dp_bt(s2, lg.Dp, lg.DB, lg.C, s_t ^ int(lg.Ht[h]))
            cands.append((v2 + lg.Hw[h], s2, p2, ['H%d' % h]))
        for e, (d, t, w, x) in enumerate(extras):
            s2 = np.array(sorted(set(idx0.tolist()) ^ set(d.tolist())), dtype=np.int64)
            if len(s2) > lg.maxn:
                continue
            v2, p2, c2 = pair_dp_bt(s2, lg.Dp, lg.DB, lg.C, s_t ^ int(t))
            cands.append((v2 + w, s2, p2, ['E%d' % e]))
        best = min(cands, key=lambda c: c[0])
        if best[0] >= INF:
            return INF, None
        keys = []
        for i, j, t in best[2]:
            pk = self.path_keys(int(i), int(j) if j >= 0 else nr, int(t))
            if pk is None:
                return best[0], None
            keys.extend(pk)
        return best[0], keys

    # ---------------------------------------------------------------- conditional decode with partner edges
    def modified(self, partners, need_nodes):
        """partners: {key (reg tuple, o, l): p_partner}; returns (Dp', DB', C', Gp', GB') with entries updated for the
        regular nodes need_nodes (others are the base values)."""
        lg = self.lg
        nr = self.nr
        nb = 4 * nr
        edges = []          # (a lifted, b lifted, w, dx)
        for key, pp in partners.items():
            ds, o, l = key[0], key[1], key[2]
            if len(ds) == 0 or len(ds) > 2:
                continue
            p0 = lg.mech.get((ds, o, l), 0.0)
            p1 = p0 + pp - 2 * p0 * pp
            p1 = min(max(p1, 1e-300), 0.5 - 1e-12)
            w1 = math.log((1 - p1) / p1)
            x0 = p0 / (1 - p0) if p0 > 0 else 0.0
            x1 = p1 / (1 - p1)
            t = 2 * o + l
            u, v = (ds[0], ds[1]) if len(ds) == 2 else (ds[0], nr)
            edges.append((u, v, t, w1, x1 - x0))
        Dp = lg.Dp
        DB = lg.DB
        C = lg.C
        Gp = lg.Gp
        GB = lg.GB
        if not edges:
            return Dp, DB, C, Gp, GB
        # ---- min-weight overlay
        tn = sorted(set([e[0] for e in edges] + [e[1] for e in edges]))
        Tn = np.array([4 * a + s for a in tn for s in range(4)], dtype=np.int64)
        pos = {int(x): i for i, x in enumerate(Tn)}
        nT = len(Tn)
        va = Tn >> 2
        sa = Tn & 3
        M = self.Dfull[va[:, None], va[None, :], sa[:, None] ^ sa[None, :]].copy()
        for (u, v, t, w1, dx) in edges:
            for s in range(4):
                a, b = pos[4 * u + s], pos[4 * v + (s ^ t)]
                if w1 < M[a, b]:
                    M[a, b] = w1
                    M[b, a] = w1
        floyd(M)
        U = np.array(sorted(set(int(x) for x in need_nodes) - {nr}), dtype=np.int64)
        Dp2 = Dp.copy()
        DB2 = DB.copy()
        overlay_update(U, self.Dfull, Tn, M, Dp2, DB2, nr)
        C2 = C.copy()
        same = va[:, None] == va[None, :]
        par = sa[:, None] ^ sa[None, :]
        for s in range(1, 4):
            m = same & (par == s)
            if m.any():
                C2[s] = min(C2[s], M[m].min())
        # ---- walk sums (Woodbury on the non-boundary block; boundary block updated directly)
        Sset = sorted(set([4 * a + s for (u, v, t, w1, dx) in edges if v < nr for a in (u, v) for s in range(4)]))
        Gp2 = Gp
        GB2 = GB
        AB2 = self.AB
        bedges = [(u, t, dx) for (u, v, t, w1, dx) in edges if v == nr]
        if bedges:
            AB2 = self.AB.copy()
            for (u, t, dx) in bedges:
                for s in range(4):
                    AB2[4 * u + s, s ^ t] += dx
        rowsU = 4 * U
        if Sset:
            S = np.array(Sset, dtype=np.int64)
            sp = {int(x): i for i, x in enumerate(S)}
            dA = np.zeros((len(S), len(S)))
            for (u, v, t, w1, dx) in edges:
                if v == nr:
                    continue
                for s in range(4):
                    a, b = sp[4 * u + s], sp[4 * v + (s ^ t)]
                    dA[a, b] += dx
                    dA[b, a] += dx
            GSS = self.Gn[np.ix_(S, S)]
            K = np.linalg.solve(np.eye(len(S)) - dA @ GSS, dA)
            rows_new = self.Gn[rowsU] + (self.Gn[np.ix_(rowsU, S)] @ K) @ self.Gn[S]
        else:
            rows_new = self.Gn[rowsU]
        Gp2 = Gp.copy()
        GB2 = GB.copy()
        cols = (4 * U[:, None] + np.arange(4)[None, :]).ravel()
        Gp2[np.ix_(U, U, np.arange(4))] = rows_new[:, cols].reshape(len(U), len(U), 4)
        GB2[U] = rows_new @ AB2
        return Dp2, DB2, C2, Gp2, GB2


from post.liftgap import _min_with_H, _sum_with_H, _xor_sorted  # noqa: E402


def cond_weights(sg, srow, partners, extras=()):
    """(w0, w1, W0, W1) of syndrome row srow (regular nodes + lambda) with partner edges and extras."""
    lg = sg.lg
    nr = sg.nr
    idx = np.flatnonzero(srow[:nr]).astype(np.int64)
    lam_obs = int(srow[nr]) if len(srow) > nr else 0
    if len(idx) > lg.maxn:
        return 0.0, 0.0, 1.0, 1.0
    need = set(idx.tolist()) | set(sg.hnodes.tolist())
    for d, t, w, x in extras:
        need.update(int(a) for a in d)
    Dp, DB, C, Gp, GB = sg.modified(partners, need)
    G = _min_with_H(idx, Dp, DB, C, lg.Hdet, lg.Hlen, lg.Ht, lg.Hw, lg.maxn)
    best = G.copy()
    F = _sum_with_H(idx, Gp, GB, lg.Hdet, lg.Hlen, lg.Ht, lg.Hx, lg.maxn)
    tot = F.copy()
    for d, t, w, x in extras:
        s2 = _xor_sorted(idx, d)
        if len(s2) > lg.maxn:
            continue
        G2 = _min_with_H(s2, Dp, DB, C, lg.Hdet, lg.Hlen, lg.Ht, lg.Hw, lg.maxn)
        F2 = _sum_with_H(s2, Gp, GB, lg.Hdet, lg.Hlen, lg.Ht, lg.Hx, lg.maxn)
        for s_ in range(4):
            v = w + G2[s_ ^ t]
            if v < best[s_]:
                best[s_] = v
            tot[s_] += x * F2[s_ ^ t]
    W = np.zeros(4)
    for s_ in range(4):
        for t in range(4):
            W[s_ ^ t] += tot[s_] * lg.vac[t]
    return best[0 + lam_obs], best[2 + lam_obs], W[0 + lam_obs], W[2 + lam_obs]
