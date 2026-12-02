# Candidate qutrit-side decoder for Steane-measured catalysts, set 3a (agent R2J_steane, 2026-10-09).
# Production acceptance (t60b, qudit rule) is unchanged.  Shots that the qudit rule rejects (PS ok) are scored by the
# Steane catalyst posterior (steanepost.py: persistent data errors and measurement-type events, at most two persistent
# errors per sector, fatal if created before the first gate-2 CC layer on the qutrit) and, when est_cat < CAP and the
# weight<=2 corrected final string reads lambda = 1, decoded with the dephasing extras in the Z sector.
#   python cand3.py pir shots(.jsonl[.gz]) n_total lam_q out.npz [CAP=0.05]
import sys, os, time, json, math, itertools, faulthandler
faulthandler.enable()
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PROTO = os.environ.get('PROTOSIM', '@QCAT_ROOT@/root/home/claude/work/protosim')
if not os.path.isdir(PROTO):
    PROTO = '@QCAT_ROOT@/root/home/claude/work/protosim'
sys.path.insert(0, PROTO)
sys.path.insert(0, os.getcwd())
sys.path.insert(0, HERE)
from post.soft import SoftAnalyzer
from post.liftgap import LiftGap2
from post.liftgap_t import decode_with_extras, rows_for
from post.decoders import fidelity
from shots import load_rows
from steanepost2 import SteanePost


def fin_table(HX):
    r, n = HX.shape
    tab = {}
    tab[(0,) * r] = np.zeros(n, dtype=np.int64)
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


def main():
    pir, shots_file, n_total, LAMQ, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    CAP = float(sys.argv[6]) if len(sys.argv) > 6 else 0.05
    limit = int(os.environ.get('LIMIT', 0))
    t0 = time.time()
    A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
    mX, mZ = A.m['X'], A.m['Z']
    lgX = mX.ilp
    lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
    M = SteanePost(pir, lgZ, mZ, LAMQ)
    qr = M.SL.qr
    print('init %.0fs' % (time.time() - t0), flush=True)
    r = load_rows(shots_file, A.ndet, len(A.outer['data_ids']))
    D = r['D']
    S = D.shape[0]
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    psok = ~D[:, ps].any(axis=1)
    catok, Mfin = qr.accept(D, r['fin'])
    lam = qr.lam(Mfin)
    ok = psok & catok & (lam == 1)
    prep_ids = np.array([j for j in range(A.ndet) if 'CPREP' in A.tags[j]], dtype=np.int64)
    quiet = ~D[:, prep_ids].any(axis=1)
    C = M.SL.codes(D)
    CC = M.SL.colcodes(C)
    mu = M.fit_mu(CC)
    # lambda after the weight<=2 correction of the raw final string
    tab = fin_table(qr.HX)
    Mr = np.array([[int(ch) for ch in s] for s in r['fin']], dtype=np.int64)
    Syn = (Mr @ qr.HX.T) % 3
    cand = np.flatnonzero(psok & ~catok)
    if limit:
        cand = cand[:limit]
    t1 = time.time()
    rec, infos, posts = [], [], []
    n_lam = 0
    for i in cand:
        e = tab[tuple(Syn[i])]
        l2 = int(((Mr[i] - e) % 3) @ qr.xL % 3)
        if l2 != 1:
            n_lam += 1
            continue
        info, post = M.explain({'X': C['X'][i], 'Z': C['Z'][i]})
        if info['est_cat'] >= CAP:
            continue
        rec.append(int(i)); infos.append(info); posts.append(post)
    rec = np.array(rec, dtype=np.int64)
    print('rows %d, production ok %d, rule-rejected %d (lambda2 != 1: %d), est_cat < %.2g: %d (%.0fs)' % (
        S, ok.sum(), len(cand), n_lam, CAP, len(rec), time.time() - t1), flush=True)
    res = dict(n_rows=S, n_ok=int(ok.sum()), n_total=n_total, idx_ok=np.flatnonzero(ok), quiet_ok=quiet[ok],
               n_quiet=int(quiet.sum()), mu_X=mu['X'], mu_Z=mu['Z'], s=r['s'])
    if len(rec):
        t2 = time.time()
        exs = [M.extras(p) for p in posts]
        print('extras built (%.0fs), mean %.1f per shot' % (time.time() - t2, np.mean([len(x) for x in exs])), flush=True)
        sh = dict(D=D[rec], fx=r['fx'][rec], fz=r['fz'][rec], psi=r['psi'][rec], ok=np.ones(len(rec), bool))
        dec = A.decode(sh, only=np.ones(len(rec), bool))
        sX = mX.syndromes(D[rec]); sZ = mZ.syndromes(D[rec])
        _, pwX = lgX.soft_decode(sX)
        _, pwZ0 = lgZ.soft_decode(sZ)
        Xz = rows_for(lgZ, sZ)
        pZ, gZ, pwZ = decode_with_extras(lgZ, Xz, exs)
        b = (r['fz'][rec][:, A.xbar_pos].sum(axis=1) % 2) ^ pZ
        a = dec['a']
        F = fidelity(r['psi'][rec], a, b)
        F0 = dec['F']
        est_cat = np.array([x['est_cat'] for x in infos])
        mapn = np.array([[len(x['map'][s][1]) if x['map'][s] else -1 for s in 'XZ'] for x in infos])
        mapc = np.array([[max([M.proc_desc(s, pc)[1] for pc in x['map'][s][1]], default=-1) if x['map'][s] else -1 for s in 'XZ'] for x in infos])
        mapt = np.array([[sum(1 for pc in x['map'][s][1] if M.proc_desc(s, pc)[2] < M.K[s]) if x['map'][s] else 0 for s in 'XZ'] for x in infos])
        pfs = np.array([[x['pf_X'], x['pf_Z']] for x in infos])
        mapw = np.array([[x['map'][s][0] if x['map'][s] else 0.0 for s in 'XZ'] for x in infos])
        ev = np.array([x['ev'] for x in infos])
        print('decoded %d recovered shots (%.0fs)' % (len(rec), time.time() - t2), flush=True)
        res.update(idx_rec=rec, pwX=pwX, pwZ=pwZ, pwZ0=pwZ0, gX=dec['gX'], gZ=gZ, gZ0=dec['gZ'], F=F, F0=F0,
                   est_cat=est_cat, quiet_rec=quiet[rec], map_n=mapn, map_c=mapc, map_t=mapt, map_w=mapw, ev=ev, pf=pfs,
                   n_extras=np.array([len(x) for x in exs]))
        est = 0.75 * pwX + pwZ + est_cat
        bad = F < 1 - 1e-6
        print('recovered: failures %d (F=1/4 %d, F=0 %d, F=1/2 %d); without extras %d; by est:' % (
            bad.sum(), (np.abs(F - .25) < 1e-6).sum(), (F < 1e-6).sum(), (np.abs(F - .5) < 1e-6).sum(), (F0 < 1 - 1e-6).sum()))
        for t in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1):
            s_ = est <= t
            print('  est<=%.0e: %d/%d (sum est %.2g)' % (t, bad[s_].sum(), s_.sum(), est[s_].sum()))
    np.savez(out, **res)
    print('total %.0fs' % (time.time() - t0))


if __name__ == '__main__':
    main()
