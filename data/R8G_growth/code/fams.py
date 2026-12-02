# Family S (agent R7H_transients): hidden single crossings.  A catalyst transient on data qutrit q of type T (Z-type
# errors are seen by X checks, X-type errors by Z checks) that one check instance c sees once, with that detection
# masked.  For every pass-stage instance c of a T-detecting check that holds q:
#   create: a fault with a nonzero T part on q from the tick of the previous T-detecting interaction with q (inclusive,
#           the noise of that tick acts after its gates) up to the tick before c's interaction with q;
#   remove: a fault with a nonzero T part on q from the tick of c's interaction up to the tick before the next
#           T-detecting interaction with q;
#   hide:   one fault on c's ancilla that shifts its outcome (readout fault at the measurement tick) or any reset or
#           one-qutrit fault of that ancilla inside its cycle (same hide list as family P).
# Removal by a weight-2 stabilizer partner is left to the coarse H family (about 12% of the single-crossing prior).
# Instances whose create-to-remove span holds no CC layer on q are skipped (no dephasing).  Counting is exact
# containment: count() returns the number of (create, remove, hide) cores inside a logged fault list.
import json, sys, os
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, '@QCAT_ROOT@/root/home/claude/work/protosim')
from fam_r7h import locmap, all_paulis, qutrit_parts, parse_cat
from famp import PFam


def build_s(pir):
    from post.transient import Transients
    lm = locmap(pir)
    cat, checks, zmeas = parse_cat(pir)
    pos = {q: i for i, q in enumerate(cat)}
    tr = Transients(pir)
    anc = {}
    for c in checks:
        anc[(c['tick'], c['typ'], tuple(sorted((int(k), int(v) % 3) for k, v in c['sup'].items())))] = c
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
    byq = {}
    for l, (t, op, tg, r) in enumerate(lm):
        if r > 0 and op in ('TDEP1', 'TDEP2', 'HDEP2', 'TXERR', 'TZERR'):
            for q in tg:
                if q in pos:
                    byq.setdefault(q, []).append(l)
    out = []
    for q in cat:
        j = pos[q]
        cct = sorted(cc.get(q, []))
        for T, ctype, part in (('Z', 'X', 1), ('X', 'Z', 0)):
            inst = sorted([i for i in tr.inst if i['key'][0] == ctype and j in i['inter']], key=lambda i: i['inter'][j])
            for k in range(1, len(inst) - 1):
                c = inst[k]
                if c['stage'] != 'pass':
                    continue
                d0, dc, d1 = inst[k - 1]['inter'][j], c['inter'][j], inst[k + 1]['inter'][j]
                if not any(d0 < x <= d1 for x in cct):
                    continue
                key = (c['tick'], ctype, tuple(sorted((int(a), int(b) % 3) for a, b in c['coef'].items())))
                ch = anc.get(key)
                if ch is None:
                    continue
                create = []; remove = []
                for l in byq.get(q, []):
                    t, op, tg, r = lm[l]
                    if op == 'HDEP2' and tg[1] != q:
                        continue
                    P = all_paulis(op)
                    m = sum(1 for p in P if qutrit_parts(op, tg, p).get(q, (0, 0))[part] != 0) / len(P)
                    if m <= 0:
                        continue
                    if d0 <= t < dc:
                        create.append([l, m])
                    if dc <= t < d1:
                        remove.append([l, m])
                a, tc = ch['anc'], ch['tick']
                rt = max([t for t in resets.get(a, []) if t < tc], default=tc - 6)
                hl = []
                for l, (t, op, tg, r) in enumerate(lm):
                    if r <= 0 or op not in ('TXERR', 'TZERR', 'TDEP1') or tg[0] != a:
                        continue
                    P = all_paulis(op)
                    if t == tc:
                        ix = 0 if ch['basis'] == 'TM' else 1
                        m = sum(1 for p in P if p[ix] != 0) / len(P)
                        if m > 0:
                            hl.append([l, m, ix])
                    elif rt <= t < tc:
                        hl.append([l, 1.0, -1])
                rc = sum(lm[l][3] * m for l, m in create)
                rr = sum(lm[l][3] * m for l, m in remove)
                rh = sum(lm[l][3] * m for l, m, _ in hl)
                R = rc * rr * rh
                if R > 0:
                    out.append(dict(q=q, T=T, k=1, tick=int(tc), key=str(c['key']), slot=int(c['slot']), create=create,
                                    remove=remove, hides=[hl], R=float(R)))
    return out


class SFam(PFam):
    """All detections masked (k = 1 here), so a core is (create, remove, hide)."""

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
            ways = 1
            for h in hm:
                ways *= sum(1 for l in locs if l in h and (h[l] < 0 or locs[l][1 + h[l]] != 0))
            n += ncr * nrm * ways
        return n

    def sample(self, rng):
        w = np.array([e['R'] for e in self.E]); w /= w.sum()
        while True:
            e = self.E[rng.choice(len(self.E), p=w)]
            part = 1 if e['T'] == 'Z' else 0
            q = e['q']
            out = []
            for role in (e['create'], e['remove']):
                pr = np.array([self.lm[l][3] * m for l, m in role]); j = rng.choice(len(role), p=pr / pr.sum())
                l = role[j][0]; t, op, tg, r = self.lm[l]
                P = [p for p in all_paulis(op) if qutrit_parts(op, tg, p).get(q, (0, 0))[part] != 0]
                out.append([l] + list(P[rng.integers(len(P))]))
            for hl in e['hides']:
                pr = np.array([self.lm[l][3] * m for l, m, _ in hl]); i = rng.choice(len(hl), p=pr / pr.sum())
                l, m, ix = hl[i]; t, op, tg, r = self.lm[l]
                P = [p for p in all_paulis(op) if ix < 0 or p[ix] != 0]
                out.append([l] + list(P[rng.integers(len(P))]))
            if len(set(f[0] for f in out)) == len(out):
                return out


if __name__ == '__main__':
    pir, outf = sys.argv[1], sys.argv[2]
    E = build_s(pir)
    json.dump(E, open(outf, 'w'))
    R = sum(e['R'] for e in E)
    by = {}
    for e in E:
        by[e['T']] = by.get(e['T'], 0) + e['R']
    print('%s: %d entries, R_S %.3e;' % (os.path.basename(pir), len(E), R), ' '.join('%s %.2e' % kv for kv in sorted(by.items())))
