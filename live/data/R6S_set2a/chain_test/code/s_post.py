"""Stage 1 of the set-2a candidate (agent R3S): Steane catalyst posterior (R2J steanepost2.py v4) on the shots that the
qudit rule rejects, with the dephasing extras expressed on the BB Z decoder rows (post/hypergap.py keep order).

    python s_post.py <pir> <shots.jsonl[.gz]> <q> <out.pkl> [--mu mu.json] [--fitmu out_mu.json] [--cap 0.05]
                     [--limit N]

Candidates: every completed shot that passes the post-selected detectors and that the qudit rule rejects, whose raw
final string corrected by the weight <= 2 lookup reads lambda = 1.  Recovered: est_cat < cap.  The pickle holds per
recovered shot est_cat, p_fatal and the extras list [(nodes, tl, -log x, x)], plus the production acceptance."""
import os, sys, time, json, pickle
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE); import r4env  # noqa: E402,F401  (protosim tree on the cloud or the laptop)
sys.path.insert(0, HERE)
from post.softbb import SoftBB  # noqa: E402
from shots import load_rows  # noqa: E402
from steanepost2 import SteanePost  # noqa: E402
import itertools  # noqa: E402


class LGShim:
    def __init__(self, hg):
        self.regs = np.asarray(hg.keep, dtype=np.int64)
        self.lam = None


def fin_table(HX):
    r, n = HX.shape
    tab = {(0,) * r: np.zeros(n, dtype=np.int64)}
    for j in range(n):
        for a in (1, 2):
            e = np.zeros(n, dtype=np.int64); e[j] = a
            tab.setdefault(tuple((HX @ e) % 3), e)
    for j, k in itertools.combinations(range(n), 2):
        for a in (1, 2):
            for b in (1, 2):
                e = np.zeros(n, dtype=np.int64); e[j] = a; e[k] = b
                tab.setdefault(tuple((HX @ e) % 3), e)
    return tab


def build(pir, q):
    A = SoftBB(pir, lam_soft=q)
    M = SteanePost(pir, LGShim(A.dec['Z']), A.m['Z'], q)
    return A, M


def main():
    a = sys.argv[1:]
    pir, shots_file, q, out = a[0], a[1], float(a[2]), a[3]
    cap = float(a[a.index('--cap') + 1]) if '--cap' in a else 0.05
    limit = int(a[a.index('--limit') + 1]) if '--limit' in a else 0
    t0 = time.time()
    A, M = build(pir, q)
    qr = A.qrule
    print('init %.0fs' % (time.time() - t0), flush=True)
    r = load_rows(shots_file, A.ndet, len(A.outer['data_ids']))
    D = r['D']
    S = D.shape[0]
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    psok = ~D[:, ps].any(axis=1)
    catok, Mf = qr.accept(D, r['fin'])
    lam = qr.lam(Mf)
    ok = psok & catok & (lam == 1)
    C = M.SL.codes(D)
    CC = M.SL.colcodes(C)
    if '--mu' in a:
        mu = json.load(open(a[a.index('--mu') + 1]))
        M.set_mu({s: np.array(mu[s]) for s in 'XZ'})
    else:
        mu = M.fit_mu(CC)
        mu = {s: [float(x) for x in mu[s]] for s in 'XZ'}
    if '--fitmu' in a:
        mu_fit = M.fit_mu(CC) if '--mu' in a else mu
        json.dump({s: [float(x) for x in mu_fit[s]] for s in 'XZ'}, open(a[a.index('--fitmu') + 1], 'w'))
        if '--mu' in a:
            M.set_mu({s: np.array(mu[s]) for s in 'XZ'})
    tab = fin_table(qr.HX)
    Mr = np.array([[int(ch) for ch in s] for s in r['fin']], dtype=np.int64)
    Syn = (Mr @ qr.HX.T) % 3
    cand = np.flatnonzero(psok & ~catok)
    if limit:
        cand = cand[:limit]
    t1 = time.time()
    infos = {}
    cache = {}
    n_lam = n_cap = 0
    for n_, i in enumerate(cand):
        e = tab.get(tuple(Syn[i]))
        if e is None or int(((Mr[i] - e) % 3) @ qr.xL % 3) != 1:
            n_lam += 1
            continue
        key = (C['X'][i].tobytes(), C['Z'][i].tobytes())     # the posterior depends on the slot codes only
        hit = cache.get(key)
        if hit is None:
            info, post = M.explain({'X': C['X'][i], 'Z': C['Z'][i]})
            ex = M.extras(post) if info['est_cat'] < cap else None
            hit = (info, ex)
            if len(cache) < 500000:
                cache[key] = hit
        info, ex = hit
        if info['est_cat'] >= cap:
            n_cap += 1
            continue
        infos[int(i)] = dict(est_cat=float(info['est_cat']), p_fatal=float(info['p_fatal']),
                             extras=[(np.asarray(nd, np.int64), int(tl), float(wl), float(x)) for nd, tl, wl, x in ex])
        if n_ and n_ % 10000 == 0:
            print('  %d of %d candidates (%.0fs)' % (n_, len(cand), time.time() - t1), flush=True)
    rec = np.array(sorted(infos), dtype=np.int64)
    print('rows %d, production ok %d, rule-rejected %d (lambda2 != 1: %d, est_cat >= %.2g: %d), recovered %d (%.0fs)'
          % (S, ok.sum(), len(cand), n_lam, cap, n_cap, len(rec), time.time() - t1), flush=True)
    res = dict(n_rows=S, n_ok=int(ok.sum()), idx_ok=np.flatnonzero(ok), s=r['s'], n_cand=len(cand), n_lam=n_lam,
               n_cap=n_cap, cap=cap, q=q, mu=mu)
    pickle.dump(dict(res=res, rec=rec, infos=infos), open(out + '.tmp', 'wb'))
    os.replace(out + '.tmp', out)
    print('total %.0fs' % (time.time() - t0), flush=True)


if __name__ == '__main__':
    main()
