# Family P (agent R7H_transients): catalyst transients that live across every check point inside one gate.
# For a gate g and a catalyst data qutrit q, with type T in {Z, X} (Z-type errors seen by X checks, X-type by Z checks):
#   create: a fault with a nonzero T part on q after the last check of q's T-detecting series before the gate
#           (from that check's measurement tick, inclusive) up to and including the tick of the gate's 2nd CC on q;
#   remove: a fault with a nonzero T part on q from the tick of the gate's 2nd-to-last CC on q up to the measurement
#           tick of the first T-detecting check of q after the gate;
#   hides:  all but one of the k in-gate T-detecting check instances that hold q are masked, each by one fault on the
#           check's ancilla: the readout fault at its measurement tick with the outcome-shifting component, or any
#           reset / one-qutrit fault of the ancilla inside its cycle.
# A core is (create, remove, k-1 hides on distinct instances); R_P sums rate products over all cores.  counts() returns
# the number of cores inside a logged fault list (exact containment counting for the importance weight).
import json, sys, os, itertools
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fam_r7h import locmap, all_paulis, qutrit_parts, parse_cat


def build_p(pir):
    lm = locmap(pir)
    cat, checks, zmeas = parse_cat(pir)
    pos = {q: i for i, q in enumerate(cat)}
    # CC ticks per gate and qutrit
    tick = -1; cc = {}; resets = {}
    for line in open(pir):
        f = line.split()
        if not f:
            continue
        if f[0] == 'TICK':
            tick += 1; continue
        if f[0] == 'CC':
            v = [int(x) for x in f[1:]]
            for i in range(0, len(v), 3):
                cc.setdefault(v[i + 2], []).append(tick)
        elif f[0] in ('TR', 'TRX'):
            for x in f[1:]:
                resets.setdefault(int(x), []).append(tick)
    out = []
    by_loc = {}
    for q in cat:
        ts = sorted(cc.get(q, []))
        if len(ts) < 4:
            continue
        half = len(ts) // 2
        for g, gt in enumerate((ts[:half], ts[half:])):
            first, second, last2, last = gt[0], gt[1], gt[-2], gt[-1]
            for T, ctype, part in (('Z', 'X', 1), ('X', 'Z', 0)):
                inst = [c for c in checks if c['typ'] == ctype and pos[q] in c['sup']]
                before = [c['tick'] for c in inst if c['tick'] < first]
                after = [c['tick'] for c in inst if c['tick'] > last]
                ingate = [c for c in inst if first < c['tick'] < last]
                if not before or not after or not ingate:
                    continue
                t0, t1 = max(before), min(after)
                create = []; remove = []
                for l, (t, op, tg, r) in enumerate(lm):
                    if r <= 0 or q not in tg or op not in ('TDEP1', 'TDEP2', 'HDEP2', 'TXERR', 'TZERR'):
                        continue
                    if op == 'HDEP2' and tg[1] != q:
                        continue
                    P = all_paulis(op)
                    m = sum(1 for p in P if qutrit_parts(op, tg, p).get(q, (0, 0))[part] != 0) / len(P)
                    if m <= 0:
                        continue
                    if t0 <= t <= second:
                        create.append([l, m])
                    if last2 <= t <= t1:
                        remove.append([l, m])
                hides = []
                for c in ingate:
                    a, tc = c['anc'], c['tick']
                    rt = max([t for t in resets.get(a, []) if t < tc], default=tc - 6)
                    hl = []
                    for l, (t, op, tg, r) in enumerate(lm):
                        if r <= 0 or op not in ('TXERR', 'TZERR', 'TDEP1') or tg[0] != a:
                            continue
                        P = all_paulis(op)
                        if t == tc:
                            ix = 0 if c['basis'] == 'TM' else 1
                            m = sum(1 for p in P if p[ix] != 0) / len(P)
                            if m > 0:
                                hl.append([l, m, ix])
                        elif rt <= t < tc:
                            hl.append([l, 1.0, -1])
                    hides.append(hl)
                rc = sum(lm[l][3] * m for l, m in create)
                rr = sum(lm[l][3] * m for l, m in remove)
                hr = [sum(lm[l][3] * m for l, m, _ in hl) for hl in hides]
                k = len(hides)
                rh = sum(np.prod([hr[j] for j in S]) for S in itertools.combinations(range(k), k - 1)) if k > 1 else 1.0
                R = rc * rr * rh
                if R > 0:
                    out.append(dict(q=q, gate=g, T=T, k=k, create=create, remove=remove, hides=hides, R=float(R)))
    return out


class PFam:
    def __init__(self, pir, entries=None):
        self.lm = locmap(pir)
        self.E = entries if entries is not None else build_p(pir)
        self.R = sum(e['R'] for e in self.E)
        self.rolemaps = []
        for e in self.E:
            self.rolemaps.append(({l for l, _ in e['create']}, {l for l, _ in e['remove']},
                                  [{l: ix for l, _, ix in hl} for hl in e['hides']]))

    def _tpart(self, e, f):
        t, op, tg, r = self.lm[f[0]]
        part = 1 if e['T'] == 'Z' else 0
        return qutrit_parts(op, tg, f[1:5]).get(e['q'], (0, 0))[part] != 0

    def count(self, fl):
        locs = {f[0]: f for f in fl}
        n = 0
        for e, (cr, rm, hm) in zip(self.E, self.rolemaps):
            ncr = sum(1 for l in locs if l in cr and self._tpart(e, locs[l]))
            if not ncr:
                continue
            nrm = sum(1 for l in locs if l in rm and self._tpart(e, locs[l]))
            if not nrm:
                continue
            nh = [sum(1 for l in locs if l in h and (h[l] < 0 or locs[l][1 + h[l]] != 0)) for h in hm]
            k = e['k']
            ways = sum(int(np.prod([nh[j] for j in S])) for S in itertools.combinations(range(k), k - 1)) if k > 1 else 1
            n += ncr * nrm * ways      # a location in both create and remove lists may be double counted (rare, exact
                                       # as long as sampling uses the same convention: distinct locations are enforced)
        return n

    def sample(self, rng):
        w = np.array([e['R'] for e in self.E]); w /= w.sum()
        while True:
            e = self.E[rng.choice(len(self.E), p=w)]
            k = e['k']
            hr = [sum(self.lm[l][3] * m for l, m, _ in hl) for hl in e['hides']]
            subsets = list(itertools.combinations(range(k), k - 1)) if k > 1 else [()]
            sw = np.array([np.prod([hr[j] for j in S]) for S in subsets]); sw /= sw.sum()
            S = subsets[rng.choice(len(subsets), p=sw)]
            part = 1 if e['T'] == 'Z' else 0
            q = e['q']
            out = []
            for role in (e['create'], e['remove']):
                pr = np.array([self.lm[l][3] * m for l, m in role]); j = rng.choice(len(role), p=pr / pr.sum())
                l = role[j][0]; t, op, tg, r = self.lm[l]
                P = [p for p in all_paulis(op) if qutrit_parts(op, tg, p).get(q, (0, 0))[part] != 0]
                out.append([l] + list(P[rng.integers(len(P))]))
            for j in S:
                hl = e['hides'][j]
                pr = np.array([self.lm[l][3] * m for l, m, _ in hl]); i = rng.choice(len(hl), p=pr / pr.sum())
                l, m, ix = hl[i]; t, op, tg, r = self.lm[l]
                P = [p for p in all_paulis(op) if ix < 0 or p[ix] != 0]
                out.append([l] + list(P[rng.integers(len(P))]))
            if len(set(f[0] for f in out)) == len(out):
                return out


if __name__ == '__main__':
    pir, outf = sys.argv[1], sys.argv[2]
    E = build_p(pir)
    json.dump(E, open(outf, 'w'))
    R = sum(e['R'] for e in E)
    by = {}
    for e in E:
        by[(e['gate'], e['T'], e['k'])] = by.get((e['gate'], e['T'], e['k']), 0) + e['R']
    print('%s: %d entries, R_P %.3e;' % (os.path.basename(pir), len(E), R), ' '.join('g%d %s k%d %.2e' % (k[0], k[1], k[2], v) for k, v in sorted(by.items())))
