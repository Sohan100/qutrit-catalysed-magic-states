"""Catalyst posterior for Steane-measured catalysts (agent R2J_steane, 2026-10-09).

The qudit rule (post/softcat_q.py) rejects every shot in which one (sector, qutrit) is flagged in two slots or a slot's
fired check set is not the support of one column of H.  Most such shots carry a persistent data error on the catalyst
(about 4e-3 per qutrit and round, mostly idling during the Steane readout), which is flagged in every later slot of its
sector.  Such an error is harmless to the output when it is created after the first gate-2 CC layer on its qutrit:
the revealed branch parities then dephase only part of the columns (Z on the CC controls of each segment between
consecutive detections, probability 1/2 each), which the outer Z decoder can absorb as extra mechanisms.  An error
created earlier spans every gate-2 layer of its qutrit and reveals the full column parity (F = 1/2).

Model per sector s (Z: X-type data errors seen by the Z blocks; X: Z-type data errors seen by the X blocks and the
final X-basis readout):
  * persistent errors (j, c): qutrit j, created in interval c (between the couplings of slots c-1 and c), active in
    every slot k >= c with an amplitude that the CC layers may negate (uniform over {1,2} in the model);
  * measurement-type events: weight-1 events (j, b) in one slot (block readout or block errors), rate mu_k per qutrit;
  * the slot observation is the support of the summed syndrome (binary detectors).
Hypotheses with at most two persistent errors per sector are enumerated exactly (vectorized over (j, c)).  Rates come
from the PIR noise model for the persistent errors (with the split of an interval at the CC ticks of the qutrit) and
from the data for mu_k (isolated single-slot flags).
    M = SteanePost(pir, lgZ, mirrorZ, lam_soft)
    M.fit_mu(codes)                          # per-slot measurement-type rates from slot codes of many shots
    info = M.explain(codes_row)              # p_fatal, map, extras
"""
import math, os, sys, re, itertools
from collections import defaultdict
import numpy as np
for _p in ('@QCAT_ROOT@/root/home/claude/work/protosim', '@QCAT_ROOT@/root/home/claude/work/protosim'):
    if os.path.isdir(_p) and _p not in sys.path:
        sys.path.insert(0, _p)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from slots import Slots

NOISE_T = ('TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')


class Timeline:
    """Global tick (every TICK line counts, as post/softcat.parse_pir_records) of the catalyst-data events."""

    def __init__(self, pir):
        lines = open(pir).read().splitlines()
        data = []
        for l in lines:
            if l.startswith('CATALYST '):
                data = [int(x) for x in l.split()[4:] if not x.startswith('init')]
                break
        self.data = data
        pos = {q: j for j, q in enumerate(data)}
        dset = set(data)
        # Steane block qutrits per check type, from the QLINK_CATBLOCK-linked readouts
        blk = {'Z': set(), 'X': set()}
        pend = None
        for l in lines:
            f = l.split()
            if not f:
                continue
            if f[0] == 'QLINK_CATBLOCK':
                pend = f[1]
            elif f[0] in ('TM', 'TMX') and pend is not None:
                blk[pend].update(int(x) for x in f[1:])
                pend = None
        self.blk = blk
        tick = -1
        cc = []                     # (idx, tick, r, q, t) PIR order, as post/transient.Transients
        ev = defaultdict(list)      # pos -> [(time, xper, zper, mper)]
        cpl = {'Z': [], 'X': []}    # coupling ticks of the Steane blocks: Z (data control), X (block control)
        fin_tick = None
        shift = None
        pend_final = False
        for l in lines:
            f = l.split()
            if not f or f[0].startswith('#'):
                continue
            op = f[0]
            if op == 'TICK':
                tick += 1
                continue
            if op == 'QLINK_FINAL':
                pend_final = True
                continue
            if op in ('TM', 'TMX') and pend_final:
                if any(int(x) in dset for x in f[1:]):
                    fin_tick = tick
                    pend_final = False
                continue
            if op in ('TX', 'TXI') and shift is None and any(int(x) in dset for x in f[1:]):
                shift = tick
                continue
            if op in ('TCZ', 'TCZI', 'TSUM', 'TSUMI'):
                tg = [int(x) for x in f[1:]]
                prs = [(tg[i], tg[i + 1]) for i in range(0, len(tg), 2)]
                # a Steane coupling: all 11 data qutrits with one block in one tick (count per tick)
                dz = [a for a, b in prs if (a in dset and b in blk['Z']) or (b in dset and a in blk['Z'])]
                dx = [b for a, b in prs if (b in dset and a in blk['X']) or (a in dset and b in blk['X'])]
                if len(dz) == len(data):
                    cpl['Z'].append(tick)
                elif len(dx) == len(data):
                    cpl['X'].append(tick)
                continue
            if op == 'CC':
                tg = [int(x) for x in f[1:]]
                for i in range(0, len(tg), 3):
                    cc.append((len(cc), tick, tg[i], tg[i + 1], pos[tg[i + 2]]))
                continue
            if op in NOISE_T:
                r = float(f[1])
                tg = [int(x) for x in f[2:]]
                if op == 'TDEP1':
                    for q in tg:
                        if q in dset:
                            ev[pos[q]].append((tick + 0.5, r / 8, r / 8, r / 8))
                elif op == 'TDEP2':
                    for i in range(0, len(tg), 2):
                        for q in tg[i:i + 2]:
                            if q in dset:
                                u = 9 * r / 80
                                ev[pos[q]].append((tick + 0.5, u, u, u))
                elif op == 'HDEP2':
                    for i in range(0, len(tg), 2):
                        q = tg[i + 1]
                        if q in dset:
                            u = 4 * r / 35
                            ev[pos[q]].append((tick + 0.5, u, u, u))
                elif op in ('TXERR', 'TZERR'):
                    for q in tg:
                        if q in dset:
                            ev[pos[q]].append((tick - 0.25, r / 2, 0.0, 0.0) if op == 'TXERR' else (tick - 0.25, 0.0, r / 2, 0.0))
        self.cc = cc
        self.ev = {t: np.array(sorted(v)) for t, v in ev.items()}
        self.fin_tick = fin_tick
        self.shift = shift
        self.cpl = cpl
        # detection ticks per sector slot: the Z/X couplings in time order, the final readout ends the X series.
        # A data error at the final readout tick (TXERR before TM, after TFI) flips the X-basis record: Z type there.
        self.det = {'Z': list(cpl['Z']), 'X': list(cpl['X']) + [fin_tick]}
        cc_by_t = defaultdict(list)
        for idx, tk, r, q, t in cc:
            cc_by_t[t].append((tk, idx))
        self.cc_by_t = {t: sorted(v) for t, v in cc_by_t.items()}
        # first gate-2 CC tick per qutrit (gate 2 starts after the logical shift)
        self.g2_first = {t: min(tk for tk, _ in v if tk > shift) for t, v in self.cc_by_t.items()}


class SteanePost:
    def __init__(self, pir, lg=None, mirror=None, lam_soft=None, cc_sig=None, mu0=3e-3, max_pairs=2):
        self.SL = SL = Slots(pir)
        self.TL = TL = Timeline(pir)
        self.n = SL.n
        for s in 'XZ':
            if len(TL.det[s]) != SL.K[s]:
                raise RuntimeError('sector %s: %d detection ticks for %d slots' % (s, len(TL.det[s]), SL.K[s]))
        self.K = SL.K
        self.mu = {s: np.full(SL.K[s], mu0) for s in 'XZ'}
        self._tables()
        self._rates()
        self.cc_sig = cc_sig
        if cc_sig is None and lg is not None:
            from post.transient import cc_signatures
            sigs, m2 = cc_signatures(pir, lam_soft)
            assert m2.circuit.num_detectors == mirror.circuit.num_detectors
            node = {int(d): i for i, d in enumerate(lg.regs)}
            drop = set(int(x) for x in getattr(mirror, 'flag_cols', []))
            cs = []
            for dets, o in sigs:
                nodes = set()
                l = 0
                for d in dets:
                    if d in drop:
                        continue
                    if lg.lam is not None and d == lg.lam:
                        l ^= 1
                        continue
                    if d in node:
                        nodes ^= {node[d]}
                cs.append((frozenset(nodes), 2 * o + l))
            self.cc_sig = cs
        self.sig_cache = {}
        self.max_comb = 8
        self.disj = {}
        self.pairs = list(itertools.combinations(range(self.n), 2))

    # ------------------------------------------------------------------ slot likelihood tables
    def _tables(self):
        """coef[s][w] (nP, 32): sum over amplitudes of the active set P (uniform) and measurement-type event sets R of
        weight w (events (j, b), each of probability m = mu/2) of [support(syn) == code]."""
        n = self.n
        self.Psets = [()] + [(j,) for j in range(n)] + list(itertools.combinations(range(n), 2))
        self.Pidx = {P: i for i, P in enumerate(self.Psets)}
        self.coef = {}
        for s in 'XZ':
            H = self.SL.H[s]
            r = H.shape[0]
            Rs = [(np.zeros(r, dtype=np.int64), 0)]
            for j in range(n):
                for b in (1, 2):
                    Rs.append(((b * H[:, j]) % 3, 1))
            for j, k in itertools.combinations(range(n), 2):
                for a in (1, 2):
                    for b in (1, 2):
                        Rs.append(((a * H[:, j] + b * H[:, k]) % 3, 2))
            Rv = np.array([x for x, _ in Rs])
            Rw = np.array([w for _, w in Rs])
            pw = (1 << np.arange(r))
            C = np.zeros((3, len(self.Psets), 1 << r))
            for pi, P in enumerate(self.Psets):
                amps = list(itertools.product((1, 2), repeat=len(P)))
                for A in amps:
                    v = np.zeros(r, dtype=np.int64)
                    for j, a in zip(P, A):
                        v = (v + a * H[:, j]) % 3
                    codes = ((((v[None, :] + Rv) % 3) != 0).astype(np.int64) * pw).sum(axis=1)
                    for w in range(3):
                        sel = Rw == w
                        C[w, pi] += np.bincount(codes[sel], minlength=1 << r) / len(amps)
            self.coef[s] = C

    def logL(self, s):
        """(nP, K, 32) log-likelihood tables for the current mu"""
        C = self.coef[s]
        m = self.mu[s] / 2.0
        L = C[0][:, None, :] + C[1][:, None, :] * m[None, :, None] + C[2][:, None, :] * (m ** 2)[None, :, None]
        return np.log(np.maximum(L, 1e-300))

    def set_mu(self, mu):
        self.mu = {s: np.asarray(mu[s], float) for s in 'XZ'}
        self.LL = {s: self.logL(s) for s in 'XZ'}

    def fit_mu(self, CC, floor=1e-5):
        """CC: dict sector -> (S, K) column codes (-1 empty, j, -2 other).  mu_k per qutrit = isolated single-slot
        flags (the qutrit flagged in no other slot of the sector) per shot and qutrit."""
        mu = {}
        for s in 'XZ':
            c = CC[s]
            S, K = c.shape
            cnt = np.zeros(K)
            for j in range(self.n):
                f = c == j
                iso = f & (f.sum(axis=1) == 1)[:, None]
                cnt += iso.sum(axis=0)
            mu[s] = np.maximum(cnt / (S * self.n), floor)
        self.set_mu(mu)
        return mu

    # ------------------------------------------------------------------ error processes
    def _rates(self):
        """Processes (j, a, b): an error on qutrit j that sector s sees, created in interval a (between the detections of
        slots a-1 and a) and removed in interval b (b = K: never), active in slots a..b-1.  Prior rho(j, a) * rho(j, b)/2
        (the removing error must carry the opposite amplitude).  phi: fraction of the (creation, removal) time mass that
        is fatal: active at the logical shift, or covering every gate-1 or every gate-2 CC layer of j (full column
        parity revealed).  sub: the non-fatal (weight, segments) combinations."""
        TL = self.TL
        self.rho, self.lprior, self.phi, self.sub, self.ab = {}, {}, {}, {}, {}
        for s in 'XZ':
            dt = TL.det[s]
            K = len(dt)
            ab = [(a, b) for a in range(K) for b in range(a + 1, K + 1)]
            self.ab[s] = (np.array([x for x, _ in ab]), np.array([y for _, y in ab]))
            rho = np.zeros((self.n, K))
            parts = {}
            for j in range(self.n):
                E = TL.ev.get(j)
                if E is None:
                    continue
                pr = (2 * E[:, 1] + 4 * E[:, 3]) if s == 'Z' else (2 * E[:, 2] + 4 * E[:, 3])
                tau = E[:, 0]
                cct = [tk for tk, _ in TL.cc_by_t.get(j, [])]
                for c in range(K):
                    lo = dt[c - 1] if c > 0 else -1e9
                    hi = dt[c]
                    m = (tau > lo) & (tau < hi)
                    tot = pr[m].sum()
                    rho[j, c] = tot
                    bnd = sorted(set([lo] + [x for x in cct if lo < x < hi] + [hi]))
                    pl = []
                    for x0, x1 in zip(bnd[:-1], bnd[1:]):
                        w = pr[m & (tau > x0) & (tau < x1)].sum()
                        if w > 0:
                            pl.append((w / tot, 0.5 * (x0 + x1) if x0 > -1e8 else x1 - 0.5))
                    parts[(j, c)] = pl
            lpr = np.full((self.n, len(ab)), -1e300)
            phi = np.ones((self.n, len(ab)))
            sub = {}
            for j in range(self.n):
                cc = TL.cc_by_t.get(j, [])
                g1 = [tk for tk, _ in cc if tk < TL.shift]
                g2 = [tk for tk, _ in cc if tk > TL.shift]
                for q, (a, b) in enumerate(ab):
                    if rho[j, a] <= 0 or (b < K and rho[j, b] <= 0):
                        continue
                    lpr[j, q] = math.log(rho[j, a]) + (math.log(rho[j, b] / 2) if b < K else 0.0)
                    rem = parts[(j, b)] if b < K else [(1.0, 1e18)]
                    fat = 0.0
                    sl = []
                    for w1, t1 in parts[(j, a)]:
                        for w2, t2 in rem:
                            w = w1 * w2
                            if (t1 < TL.shift < t2) or (g1 and t1 < g1[0] and t2 > g1[-1]) or (g2 and t1 < g2[0] and t2 > g2[-1]):
                                fat += w
                                continue
                            bounds = [t1] + list(dt[a:b]) + ([t2] if b < K else [])
                            segs = []
                            for x0, x1 in zip(bounds[:-1], bounds[1:]):
                                sg = tuple(idx for tk, idx in cc if x0 < tk < x1)
                                if sg:
                                    segs.append(sg)
                            sl.append((w, tuple(segs)))
                    phi[j, q] = fat
                    sub[(j, q)] = sl
            self.rho[s] = rho
            self.lprior[s] = lpr
            self.phi[s] = phi
            self.sub[s] = sub

    # ------------------------------------------------------------------ per-sector posterior
    def sector_post(self, s, codes, M=24, top=1e-7):
        """codes: (K,) bit codes of one shot's slots in sector s.  Hypotheses: none, one process (all), two processes on
        different qutrits (among the M best single processes).  Returns (list of (weight, processes), p_fatal)."""
        LL = self.LL[s]
        K = self.K[s]
        n = self.n
        ks = np.arange(K)
        LE = LL[0, ks, codes]
        L1 = LL[1:1 + n][:, ks, codes]
        D1 = L1 - LE[None, :]
        P1 = np.concatenate([np.zeros((n, 1)), np.cumsum(D1, axis=1)], axis=1)
        A, B = self.ab[s]
        S1 = P1[:, B] - P1[:, A] + self.lprior[s]                     # (n, NAB)
        base = LE.sum()
        flat = S1.ravel()
        M = min(M, flat.size)
        topi = np.argpartition(-flat, M - 1)[:M]
        topi = topi[np.argsort(-flat[topi])]
        js = topi // S1.shape[1]
        qs = topi % S1.shape[1]
        # pairs among the top singles, different qutrits
        pr_ll, pr_h = [], []
        L2cache = {}
        for u in range(M):
            for v in range(u + 1, M):
                j1, j2 = int(js[u]), int(js[v])
                if j1 == j2:
                    continue
                a1, b1 = int(A[qs[u]]), int(B[qs[u]])
                a2, b2 = int(A[qs[v]]), int(B[qs[v]])
                lo, hi = max(a1, a2), min(b1, b2)
                ov = 0.0
                if lo < hi:
                    key = (min(j1, j2), max(j1, j2))
                    Q = L2cache.get(key)
                    if Q is None:
                        p = self.Pidx[key]
                        L2 = LL[p, ks, codes]
                        Q = np.concatenate([[0.0], np.cumsum(L2 - LE - D1[j1] - D1[j2])])
                        L2cache[key] = Q
                    ov = Q[hi] - Q[lo]
                pr_ll.append(flat[topi[u]] + flat[topi[v]] + ov)
                pr_h.append((u, v))
        # same-qutrit pairs (agent R2J_steane v3): two disjoint processes on one qutrit (a transient, then a later
        # error), for the qutrits of the best single processes
        disj = self.disj.get(s)
        if disj is None:
            disj = self.disj[s] = np.argwhere(B[:, None] <= A[None, :])
        seen_j = []
        for u in range(M):
            j = int(js[u])
            if j in seen_j:
                continue
            seen_j.append(j)
            if len(seen_j) > 4:
                break
            V = S1[j][disj[:, 0]] + S1[j][disj[:, 1]]
            keep = np.flatnonzero(V > flat[topi[0]] - 40.0)
            for k in keep:
                pr_ll.append(float(V[k]))
                pr_h.append(('same', j, int(disj[k, 0]), int(disj[k, 1])))
        # v4: a third process disjoint in time from both processes of one of the best pairs (e.g. an early transient
        # before two late errors); its slots are empty under the pair, so its single score adds
        def procs_of(h):
            if h[0] == 'same':
                return [(h[1], h[2]), (h[1], h[3])]
            u, v = h
            return [(int(js[u]), int(qs[u])), (int(js[v]), int(qs[v]))]
        n2 = len(pr_ll)
        if n2:
            order = np.argsort(-np.array(pr_ll))[:30]
            for k in order:
                ps2 = procs_of(pr_h[k])
                iv = [(int(A[q]), int(B[q])) for _, q in ps2]
                for u in range(M):
                    j3, q3 = int(js[u]), int(qs[u])
                    if (j3, q3) in ps2:
                        continue
                    a3, b3 = int(A[q3]), int(B[q3])
                    if all(b3 <= a or a3 >= b for a, b in iv):
                        pr_ll.append(pr_ll[k] + float(flat[topi[u]]))
                        pr_h.append(('tri', ps2[0], ps2[1], (j3, q3)))
        pr_ll = np.array(pr_ll) if pr_ll else np.zeros(0)
        mx = max(0.0, flat.max(), pr_ll.max() if len(pr_ll) else -np.inf)
        w0 = math.exp(0.0 - mx)
        W1 = np.exp(S1 - mx)
        W2 = np.exp(pr_ll - mx)
        tot = w0 + W1.sum() + W2.sum()
        phi = self.phi[s]
        pf = (W1 * phi).sum()
        for k, h in enumerate(pr_h):
            if h[0] == 'tri':
                q = 1.0
                for (jj, qq) in h[1:]:
                    q *= 1 - phi[jj, qq]
                pf += W2[k] * (1 - q)
                continue
            if h[0] == 'same':
                f1 = phi[h[1], h[2]]
                f2 = phi[h[1], h[3]]
            else:
                u, v = h
                f1 = phi[js[u], qs[u]]
                f2 = phi[js[v], qs[v]]
            pf += W2[k] * (1 - (1 - f1) * (1 - f2))
        pf /= tot
        out = []
        thr = top * tot
        if w0 > thr:
            out.append((w0 / tot, ()))
        for j, q in zip(*np.nonzero(W1 > thr)):
            out.append((W1[j, q] / tot, ((int(j), int(q)),)))
        for k in np.flatnonzero(W2 > thr):
            h = pr_h[k]
            if h[0] == 'tri':
                out.append((W2[k] / tot, tuple((int(a), int(b)) for a, b in h[1:])))
            elif h[0] == 'same':
                out.append((W2[k] / tot, ((h[1], h[2]), (h[1], h[3]))))
            else:
                u, v = h
                out.append((W2[k] / tot, ((int(js[u]), int(qs[u])), (int(js[v]), int(qs[v])))))
        out.sort(key=lambda x: -x[0])
        return out, float(pf), base + mx + math.log(tot)

    def _outcome_sigs(self, segs):
        r = self.sig_cache.get(segs)
        if r is None:
            from post.transient import outcomes
            r = []
            for sset, w in outcomes(segs):
                nodes = frozenset()
                t = 0
                for i in sset:
                    nd, tt = self.cc_sig[i]
                    nodes = nodes ^ nd
                    t ^= tt
                r.append((nodes, t, w))
            self.sig_cache[segs] = r
        return r

    def explain(self, codes, max_hyp=40):
        """codes: dict sector -> (K,) bit codes.  Returns (dict(p_fatal, est_cat, map, ev), posts)."""
        post = {}
        ev = 0.0
        pf_s = {}
        for s in 'XZ':
            hl, pf, lev = self.sector_post(s, codes[s])
            post[s] = hl[:max_hyp]
            ev += lev
            pf_s[s] = pf
        p_fatal = 1 - (1 - pf_s['X']) * (1 - pf_s['Z'])
        res = dict(p_fatal=p_fatal, est_cat=0.5 * p_fatal, ev=ev, pf_X=pf_s['X'], pf_Z=pf_s['Z'],
                   map={s: post[s][0] if post[s] else None for s in 'XZ'})
        return res, post

    def proc_desc(self, s, proc):
        j, q = proc
        A, B = self.ab[s]
        return (j, int(A[q]), int(B[q]))

    def extras(self, post, rel=1e-4, max_h=12, max_segs=8):
        """Z-sector extras from the non-fatal parts of the hypotheses of both sectors (independent sectors)."""
        comp = {}
        for s in 'XZ':
            items = defaultdict(float)
            hl = post[s][:max_h]
            if not hl:
                comp[s] = {(): 1.0}
                continue
            w_top = hl[0][0]
            for w, procs in hl:
                if w < rel * w_top:
                    break
                parts = [(w, ())]
                for pc in procs:
                    sl = self.sub[s].get(pc, [])
                    parts = [(wp * w2, sg + segs) for wp, sg in parts for w2, segs in sl]
                for wp, sg in parts:
                    items[tuple(sorted(set(sg)))] += wp
            comp[s] = items
        comb = defaultdict(float)
        for sx, wx in comp['X'].items():
            for sz, wz in comp['Z'].items():
                w = wx * wz
                if w > 0:
                    comb[tuple(sorted(set(sx) | set(sz)))] += w
        if len(comb) > self.max_comb:
            comb = dict(sorted(comb.items(), key=lambda kv: -kv[1])[:self.max_comb])
        acc = defaultdict(float)
        w_noflip = 0.0
        tot = 0.0
        if len(self.sig_cache) > 20000:
            self.sig_cache = {}
        for segs, w in comb.items():
            tot += w
            if not segs:
                w_noflip += w
                continue
            if len(segs) > max_segs:
                segs = segs[:max_segs]
            for nodes, tl, wt in self._outcome_sigs(segs):
                if not nodes and tl == 0:
                    w_noflip += w * wt
                else:
                    acc[(nodes, tl)] += w * wt
            w_noflip += w / (1 << len(segs))
        out = []
        if tot <= 0:
            return out
        w_noflip = max(w_noflip, 1e-300)
        for (nodes, tl), p in acc.items():
            x = p / w_noflip
            out.append((np.array(sorted(nodes), dtype=np.int64), tl, -math.log(max(x, 1e-300)), x))
        return out
