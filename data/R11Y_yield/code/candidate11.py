# Candidate qutrit-side decoder (agent C_catrule): production acceptance unchanged; shots that the catalyst rule
# rejects are scored by the catalyst posterior (catpost.py) and decoded with its dephasing extras.
#   python3 candidate.py pir shots(.jsonl[.gz]) n_total lam_q out.npz [limit_rows]
import sys, os, time, json, math
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
PROTO = os.environ.get('PROTOSIM', '@QCAT_ROOT@/root/home/claude/work/protosim')
if not os.path.isdir(PROTO):
    PROTO = '@QCAT_ROOT@/root/home/claude/work/protosim'
sys.path.insert(0, PROTO)
sys.path.insert(0, os.getcwd())
sys.path.insert(0, HERE)
# R7D: catpost.py, shots.py and the rest live in C_catrule/code
for _c in ('@QCAT_ROOT@/data/C_catrule/code', '@QCAT_ROOT@/data/C_catrule/code'):
    if os.path.isdir(_c) and _c not in sys.path:
        sys.path.insert(1, _c)
from post.soft import SoftAnalyzer
from post.liftgap import LiftGap2
from post.liftgap_t import decode_with_extras, rows_for
from post.decoders import fidelity
from shots import load_rows
from catpost import CatPosterior


def main():
    pir, shots_file, n_total, LAMQ, out = sys.argv[1], sys.argv[2], int(sys.argv[3]), float(sys.argv[4]), sys.argv[5]
    QREC_ARG = float(sys.argv[6]) if len(sys.argv) > 6 else 0.0
    CAP_ARG = float(sys.argv[7]) if len(sys.argv) > 7 else 0.0
    limit = int(sys.argv[8]) if len(sys.argv) > 8 else 0
    offset = int(sys.argv[9]) if len(sys.argv) > 9 else 0
    kappa_m = float(os.environ.get('KAPPA_M', 0.5))
    max_missing = int(os.environ.get('MAX_MISSING', 2))
    max_resid = int(os.environ.get('MAX_RESID', 0))
    global CAP
    CAP = CAP_ARG or float(os.environ.get('CAT_CAP', 0.01))
    t0 = time.time()
    A = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=LAMQ, rej_mode='mark')
    mX, mZ = A.m['X'], A.m['Z']
    lgX = mX.ilp
    lgZ = LiftGap2(mZ, drop_dets=mZ.flag_cols)
    QREC = QREC_ARG or float(os.environ.get('QREC', 0)) or LAMQ
    if QREC != LAMQ:
        A2 = SoftAnalyzer(pir, policy='tl2s', rejw='layers', xdec='lift2', tref='g1', lam_soft=QREC, rej_mode='mark')
    else:
        A2 = A
    CP = CatPosterior(pir, lgZ, mZ, LAMQ, catfinal=A.catfinal, kappa_m=kappa_m, max_missing=max_missing,
                      max_resid=max_resid)
    print('init %.0fs; persistent table %d patterns' % (time.time() - t0, len(CP.T)), flush=True)
    r = load_rows(shots_file, A.ndet, len(A.outer['data_ids']))
    D = r['D']
    S_all = D.shape[0]
    hi = (offset + limit) if limit else S_all
    sl = np.zeros(S_all, dtype=bool)
    sl[offset:hi] = True
    ps = np.array([('PS' in A.tags[j]) for j in range(A.ndet)], dtype=bool)
    psok = ~D[:, ps].any(axis=1)
    lam_raw, syn0 = A.catfinal.decode(r['fin'], correct=False)
    tl2 = A.cser.accept_matrix2(D)
    ok = psok & tl2 & syn0 & (lam_raw == 1)
    CP.fit(D[ok])
    S = S_all
    # pre-filter: a series that deviates from its first deviation through its last slot, with the first deviation at a
    # check tick before the first gate-2 layer, is an early persistent error (fatal); skip such shots
    early = np.zeros(S, dtype=bool)
    # v3: also skip when the first deviation's check interval contains a first gate-2 layer (the creation time is
    # ambiguous between fatal and late; the tuning chunks of dev17l and dev18j showed F = 1/2 failures there)
    g2 = max(CP.g2_first.values())
    # R7D: soft catalyst preparation (cat_prep_soft) puts the preparation detectors at the head of the TL2 series;
    # the posterior's slot model (transient.py) holds pass and final slots only, so the pre-filter uses those, and
    # a shot with a fired soft preparation detector is never recovered (conservative)
    prep_soft = [j for j in range(A.ndet) if ('CPREP' in A.tags[j] and 'SOFT' in A.tags[j])]
    prepdev = D[:, prep_soft].any(axis=1) if prep_soft else np.zeros(S, dtype=bool)
    pss = set(prep_soft)
    for key, ds in A.cser.series.items():
        ds = [d for d in ds if d not in pss]
        M = D[:, ds]
        cnt = M.sum(axis=1)
        fdev = np.argmax(M, axis=1)
        L = len(ds)
        contig = (cnt == (L - fdev)) & (cnt >= 2)
        tk = np.array(CP.slot_ticks[key])
        prev = np.where(fdev > 0, tk[np.maximum(fdev - 1, 0)], -1)
        early |= contig & (prev < g2)
    cand = np.flatnonzero(psok & ~(tl2 & syn0) & sl & ~early & ~(syn0 & (lam_raw != 1)) & ~prepdev)
    # R11Y: only rows of a subset (env R11Y_SUBSET: json with 'added' [{'pos': row}]) are scored
    if os.environ.get('R11Y_SUBSET'):
        _sub = np.array(sorted(a['pos'] for a in json.load(open(os.environ['R11Y_SUBSET']))['added']), dtype=np.int64)
        cand = cand[np.isin(cand, _sub)]
    print('soft prep detectors %d, shots with a fired one %d' % (len(prep_soft), int(prepdev.sum())), flush=True)
    print('candidates %d after the early-persistent pre-filter (%d skipped)' % (len(cand), int((psok & ~(tl2 & syn0) & sl & early).sum())), flush=True)
    t1 = time.time()
    infos = {}
    nlam = 0
    for i in cand:
        inf = CP.explain2(D[i], r['fin'][i], bool(syn0[i]), int(lam_raw[i]))
        if inf is None:
            continue
        if inf['lam'] != 1:
            nlam += 1
            continue
        if inf['est_cat'] >= CAP:
            continue
        infos[int(i)] = inf
    rec = np.array(sorted(infos), dtype=np.int64)
    print('rows %d, production ok %d, catalyst-rejected %d, explained with lambda=1 and est_cat<cap: %d (lambda!=1 %d) (%.0fs)'
          % (S, ok.sum(), len(cand), len(rec), nlam, time.time() - t1), flush=True)
    res = dict(n_rows=S, n_ok=int(ok.sum()), n_total=n_total, idx_ok=np.flatnonzero(ok), s=r['s'], offset=offset, hi=hi)
    if len(rec):
        sh = dict(D=D, fx=r['fx'], fz=r['fz'], psi=r['psi'], ok=ok)
        mask = np.zeros(S, dtype=bool)
        mask[rec] = True
        t2 = time.time()
        dec = A2.decode(sh, only=mask)
        Dr = D[rec]
        sX = A2.m['X'].syndromes(Dr)
        sZ = mZ.syndromes(Dr)
        _, pwX = A2.m['X'].ilp.soft_decode(sX)
        exs = [infos[int(i)]['extras'] for i in rec]
        pZ, gZ, pwZ = decode_with_extras(lgZ, rows_for(lgZ, sZ), exs)
        b = (r['fz'][rec][:, A.xbar_pos].sum(axis=1) % 2) ^ pZ
        a = dec['a'][rec]
        F = fidelity(r['psi'][rec], a, b)
        gX = dec['gX'][rec]
        est_cat = np.array([infos[int(i)]['est_cat'] for i in rec])
        pf = np.array([infos[int(i)]['p_fatal'] for i in rec])
        pxl = np.array([infos[int(i)]['p_xl'] for i in rec])
        plw = np.array([infos[int(i)]['p_lw'] for i in rec])
        pme = np.array([infos[int(i)]['meas'] for i in rec])
        print('decoded %d recovered shots (%.0fs)' % (len(rec), time.time() - t2), flush=True)
        res.update(idx_rec=rec, pwX=pwX, pwZ=pwZ, gX=gX, gZ=gZ, F=F, est_cat=est_cat, p_fatal=pf, p_xl=pxl, p_lw=plw,
                   p_meas=pme, syn0=syn0[rec], tl2=tl2[rec])
        est = 0.75 * pwX + pwZ + est_cat
        bad = F < 1 - 1e-6
        print('recovered: failures %d (F=1/4 %d, F=0 %d, F=1/2 %d); by est: ' % (
            bad.sum(), (np.abs(F - .25) < 1e-6).sum(), (F < 1e-6).sum(), (np.abs(F - .5) < 1e-6).sum()), end='')
        for t in (1e-6, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1):
            s = est <= t
            print('<=%.0e: %d/%d (sum est %.2g)  ' % (t, bad[s].sum(), s.sum(), est[s].sum()), end='')
        print()
    np.savez(out, **res)
    print('total %.0fs' % (time.time() - t0))


main()
