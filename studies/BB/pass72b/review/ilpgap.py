"""Reviewer: exact and stronger forced class weights for selected production shots.

For each shot (chunk seed, row) and each class c = c0 + 2 c1 of the two observables, as follows:
  tess_preset: Tesseract on the forced DEM with the decoders benchmark's preset (beam 15, 16 index orders,
               pqlimit 2e5), as studies/BB/decoders/REPORT.md;
  (a wider Tesseract run, beam 40 and 32 orders, took over 20 minutes per shot and was dropped);
  ilp:         the exact minimum weight (HiGHS MIP: binary e_j per DEM mechanism, H e = s and L e = c mod 2 through
               integer slacks, cost ln((1 - p_j)/p_j)), with a time limit; we report the objective, the dual bound
               and whether HiGHS proved it optimal.
The gap of each method is min over c != GARI's class of W(c) minus W(GARI's class), in dB.

    python ilpgap.py <noise> <p> <tlim s> <out json> <chunk:row> [<chunk:row> ...]
"""
import json
import os
import sys
import time

import numpy as np
import highspy

P72 = '@QCAT_ROOT@/studies/BB/pass72b'
sys.path.insert(0, P72 + '/code')
from mirror72 import JointMirror, dem_matrices  # noqa: E402
from tess72 import TessGap  # noqa: E402
import qrule72  # noqa: E402

DB = 10.0 / np.log(10.0)
noise, p, tlim, jout = sys.argv[1], sys.argv[2], float(sys.argv[3]), sys.argv[4]
shots = [tuple(int(x) for x in a.split(':')) for a in sys.argv[5:]]
pir = '%s/pir/p72b_%s_%s.pir' % (P72, noise, p)
M = JointMirror(pir, qrule72.q0(noise, float(p)))
dem = M.dem()
H, L, pri, bad = dem_matrices(dem)
H = H.tocsr()
L = L.tocsr()
ne = H.shape[1]
w = np.log((1 - pri) / pri)
TESS = os.environ.get('TESS', '1') == '1'
T1 = TessGap(dem, beam=15, pq=200000, nord=16) if TESS else None
T2 = None


def ilp(s, c):
    h = highspy.Highs()
    h.setOptionValue('output_flag', False)
    h.setOptionValue('time_limit', tlim)
    h.setOptionValue('mip_rel_gap', 0.0)
    h.setOptionValue('threads', 1)
    inf = highspy.kHighsInf
    rows = [(H, s), (L, np.array([c & 1, c >> 1]))]
    nk = sum(R.shape[0] for R, _ in rows)
    nv = ne + nk
    lower = np.zeros(nv)
    upper = np.ones(nv)
    cost = np.r_[w, np.zeros(nk)]
    off = ne
    A_rows = []
    for R, rhs in rows:
        for i in range(R.shape[0]):
            cols = R.indices[R.indptr[i]:R.indptr[i + 1]]
            upper[off] = max(0, len(cols) // 2)
            A_rows.append((np.r_[cols, off], np.r_[np.ones(len(cols)), -2.0], float(rhs[i])))
            off += 1
    h.addVars(nv, lower, upper)
    h.changeColsCost(nv, np.arange(nv, dtype=np.int32), cost)
    h.changeColsIntegrality(nv, np.arange(nv, dtype=np.int32),
                            np.array([highspy.HighsVarType.kInteger] * nv))
    for idx, val, rhs in A_rows:
        h.addRow(rhs, rhs, len(idx), idx.astype(np.int32), val)
    t0 = time.time()
    h.run()
    info = h.getInfo()
    st = h.modelStatusToString(h.getModelStatus())
    obj = info.objective_function_value if info.primal_solution_status == 2 else np.inf
    return dict(obj=float(obj), bound=float(info.mip_dual_bound), status=st, sec=round(time.time() - t0, 1))


res = []
for ch, r in shots:
    z = np.load('%s/out/prod/p72b.%s.%s.s%d.dec.npz' % (P72, noise, p, ch))
    syn = np.unpackbits(z['syn'], axis=1)[r, :int(z['nd'])]
    chat = int(z['pred'][r, 0]) + 2 * int(z['pred'][r, 1])
    out = dict(chunk=ch, row=r, chat=chat)
    il = []
    for c in (range(4) if os.environ.get('ILP', '1') == '1' else ()):
        il.append(ilp(syn, c))
        print('  ilp class %d: %s' % (c, il[-1]), flush=True)
    for name, T in ((('tess_preset', T1),) if TESS else ()):
        t0 = time.time()
        W, low, cpu = T.class_weights(syn, full=True)
        out[name] = dict(W_dB=(W * DB).round(2).tolist(), sec=round(time.time() - t0, 1))

    out['ilp'] = il
    for name in (('tess_preset',) if TESS else ()):
        W = np.array(out[name]['W_dB'])
        out[name]['gap_dB'] = float(np.min(np.delete(W, chat)) - W[chat])
    Wi = np.array([x['obj'] for x in il] or [np.nan] * 4) * DB
    Bi = np.array([x['bound'] for x in il] or [np.nan] * 4) * DB
    out['ilp_gap_dB'] = float(np.min(np.delete(Wi, chat)) - Wi[chat])
    # a safe bracket on the exact gap from the bounds: lower = min other bound - own objective
    out['ilp_gap_lower_dB'] = float(np.min(np.delete(Bi, chat)) - Wi[chat])
    out['ilp_all_optimal'] = bool(il) and all(x['status'] == 'Optimal' for x in il)
    res.append(out)
    print(json.dumps(out), flush=True)
    json.dump(res, open(jout, 'w'), indent=1)
