# Paired P(Y) evaluation of the Steane catalyst posterior (agent R2J_steane).  Arms on the same shots:
#   PROD    production (t60b npz: qudit rule, est = 0.75 pwX + pwZ)
#   CAND    PROD plus the recovered shots (cand3.py npz, est = 0.75 pwX + pwZ + est_cat)
#   +A3     restart of a catalyst preparation round that fires (agent E): keep shots with a quiet preparation round,
#           attempts n_total * P(quiet) with P(quiet) over the completed shots
#   python3 eval3.py out.json chunk_stem [chunk_stem ...]     stem: path without .engine.json (prod npz next to it)
import sys, os, json, glob
import numpy as np
from scipy.stats import chi2
FAIL = 1e-6
YS = (0.3, 0.25, 0.2, 0.15, 0.1)
PT = (1e-4, 1e-5, 1e-6)


def ul(k):
    return 0.5 * chi2.ppf(0.9, 2 * (k + 1))


def ll(k):
    return 0.5 * chi2.ppf(0.1, 2 * k) if k > 0 else 0.0


class Arm:
    def __init__(self, est, bad, src, nt):
        o = np.argsort(est, kind='stable')
        self.est, self.bad, self.src = est[o], np.clip(bad[o], 0, None), src[o]
        self.nt = nt
        self.cs = np.concatenate([[0.0], np.cumsum(self.bad)])
        self.ck = np.concatenate([[0], np.cumsum(self.bad > FAIL)])

    def at_n(self, n):
        if n <= 0 or n > len(self.est):
            return None
        S = self.cs[n]; k = int(self.ck[n]); mb = S / k if k else 1.0
        return dict(n=int(n), Y=n / self.nt, P=S / n, k=k, lo=ll(k) * mb / n, hi=ul(k) * mb / n, cut=float(self.est[n - 1]),
                    nrec=int(self.src[:n].sum()))

    def at_y(self, Y):
        return self.at_n(int(np.ceil(Y * self.nt - 1e-9)))

    def y_at_p(self, t):
        n = len(self.est)
        if n == 0:
            return None
        P = self.cs[1:] / np.arange(1, n + 1)
        ok = np.flatnonzero(P <= t)
        return self.at_n(ok[-1] + 1) if len(ok) else None


def load(stems):
    E = dict(pe=[], pb=[], pq=[], pid=[], ce=[], cb=[], cq=[], cid=[], nt=0, nrows=0, nquiet=0, ncomp=0)
    for st in stems:
        ej = st + '.engine.json'
        pn = sorted(glob.glob(st + '.jsonl.q*.npz'))
        cn = st + '.cand.npz'
        if not (os.path.exists(ej) and pn and os.path.exists(cn)):
            print('missing', st, os.path.exists(ej), bool(pn), os.path.exists(cn))
            continue
        z = np.load(pn[0]); c = np.load(cn)
        nt = int(json.load(open(ej))['agg']['shots'])
        assert len(z['F']) == int(c['n_ok']), (st, len(z['F']), int(c['n_ok']))
        tag = os.path.basename(st)
        E['pe'].append(0.75 * z['pwX'] + z['pwZ']); E['pb'].append(1 - z['F']); E['pq'].append(c['quiet_ok'])
        E['pid'].extend((tag, int(i)) for i in c['idx_ok'])
        if 'idx_rec' in c.files and len(c['idx_rec']):
            E['ce'].append(0.75 * c['pwX'] + c['pwZ'] + c['est_cat']); E['cb'].append(1 - c['F']); E['cq'].append(c['quiet_rec'])
            E['cid'].extend((tag, int(i)) for i in c['idx_rec'])
        E['nt'] += nt; E['nrows'] += int(c['n_rows']); E['nquiet'] += int(c['n_quiet'])
    return E


def main():
    out = sys.argv[1]
    E = load(sys.argv[2:])
    pe, pb, pq = np.concatenate(E['pe']), np.concatenate(E['pb']), np.concatenate(E['pq']).astype(bool)
    ce = np.concatenate(E['ce']) if E['ce'] else np.zeros(0)
    cb = np.concatenate(E['cb']) if E['cb'] else np.zeros(0)
    cq = np.concatenate(E['cq']).astype(bool) if E['cq'] else np.zeros(0, bool)
    nt = E['nt']; pquiet = E['nquiet'] / E['nrows']
    arms = {
        'PROD': Arm(pe, pb, np.zeros(len(pe), np.int8), nt),
        'CAND': Arm(np.concatenate([pe, ce]), np.concatenate([pb, cb]), np.concatenate([np.zeros(len(pe), np.int8), np.ones(len(ce), np.int8)]), nt),
        'PROD+A3': Arm(pe[pq], pb[pq], np.zeros(int(pq.sum()), np.int8), nt * pquiet),
        'CAND+A3': Arm(np.concatenate([pe[pq], ce[cq]]), np.concatenate([pb[pq], cb[cq]]),
                       np.concatenate([np.zeros(int(pq.sum()), np.int8), np.ones(int(cq.sum()), np.int8)]), nt * pquiet),
    }
    res = dict(n_total=nt, n_rows=E['nrows'], p_quiet=pquiet, n_prod=len(pe), n_rec=len(ce), arms={})
    print('attempts %d, completed %d, P(quiet prep) %.4f, production accepted %d (%.4f), recovered %d (%.4f)' % (
        nt, E['nrows'], pquiet, len(pe), len(pe) / nt, len(ce), len(ce) / nt))
    fm = lambda r: '-' if r is None else ('%.2e [%.1e,%.1e] k%d/%d' % (r['P'], r['lo'], r['hi'], r['k'], r['n']))
    for name, a in arms.items():
        d = dict(Ymax=len(a.est) / a.nt, at_y={}, y_at_p={})
        s = '%-8s Ymax %.4f |' % (name, d['Ymax'])
        for Y in YS:
            r = a.at_y(Y); d['at_y'][str(Y)] = r
            s += ' Y%.2f %s |' % (Y, fm(r))
        for t in PT:
            r = a.y_at_p(t); d['y_at_p'][str(t)] = r
            s += ' P<=%.0e: Y %s |' % (t, '-' if r is None else '%.4f (k%d)' % (r['Y'], r['k']))
        print(s)
        res['arms'][name] = d
    # paired gains and losses: shots accepted by one arm at its cut for Y and not by the other
    pid = E['pid']; cid = E['cid']
    keyP = np.array(['%s:%d' % x for x in pid]); keyC = np.array(['%s:%d' % x for x in cid])
    allkeys = np.concatenate([keyP, keyC])
    res['paired'] = {}
    for base, cand in (('PROD', 'CAND'), ('PROD+A3', 'CAND+A3')):
        A0, A1 = arms[base], arms[cand]
        for Y in YS:
            r0, r1 = A0.at_y(Y), A1.at_y(Y)
            if r0 is None or r1 is None:
                continue
            # rebuild membership: sort orders differ, recompute by thresholds on est with ties broken by order
            e0 = A0.est[r0['n'] - 1]; e1 = A1.est[r1['n'] - 1]
            s0 = (A0.est <= e0); s1 = (A1.est <= e1)
            # failures in each accepted set
            k0 = int((A0.bad[:r0['n']] > FAIL).sum()); k1 = int((A1.bad[:r1['n']] > FAIL).sum())
            kr = int(((A1.bad[:r1['n']] > FAIL) & (A1.src[:r1['n']] == 1)).sum())
            # production shots dropped by the candidate at this Y (accepted in base, not within the candidate's n)
            nprod_in1 = int((A1.src[:r1['n']] == 0).sum())
            kprod_in1 = int(((A1.bad[:r1['n']] > FAIL) & (A1.src[:r1['n']] == 0)).sum())
            res['paired']['%s-%s@%.2f' % (base, cand, Y)] = dict(k_base=k0, k_cand=k1, k_cand_recovered=kr,
                                                                  n_base=r0['n'], n_cand_prod=nprod_in1, n_cand_rec=r1['nrec'],
                                                                  k_cand_prod=kprod_in1)
            print('%s vs %s at Y %.2f: failures %d -> %d (recovered shots %d of %d accepted, their failures %d; production shots kept %d of %d, their failures %d)' % (
                base, cand, Y, k0, k1, r1['nrec'], r1['n'], kr, nprod_in1, r0['n'], kprod_in1))
    json.dump(res, open(out, 'w'), indent=1, default=float)


main()
