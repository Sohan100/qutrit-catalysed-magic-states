"""Analysis of the case-control studies: forced-gap post-selection curves and the Tesseract audit.

  python analyze_cc.py     writes soft_gap.csv, tess_audit.csv and swap.csv in the decoders folder

Case-control weights.  For decoder X and event E (block or logical 0), every shot X fails is in S with weight 1.
Each shot of the random sample R that X does not fail stands for (N - F_X) / (|R| - |R and F_X|) shots, and
shots of S outside R that X does not fail get weight 0.  Accepting the shots with the largest gap, we report the
accepted failures and the weighted accepted fraction at fixed rejection rates.

Gap for decoder X on a shot: Delta_X = W*(1 - p0_X) - min(W*(p0_X), W_X), where p0_X is X's logical-0 prediction,
W_X the weight of X's own solution (when X returns one) and W*(t) the lightest valid solution in logical-0 class t
found by the forced decoders.  Delta_X < 0 means a lighter solution exists in the other class (we count these
shots and report the error rate with the prediction swapped to the lighter class).
"""
import sys
sys.dont_write_bytecode = True
import csv
import glob
import os
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import points  # noqa: E402
import analyze  # noqa: E402

D = points.D
CC = os.path.join(D, 'cc')
REJ = [0.0, 1e-4, 3e-4, 1e-3, 3e-3, 1e-2, 3e-2, 0.1, 0.3]


def base_arrays(stem, dec, sel):
    res = analyze.load(stem, dec, set(sel['blocks'].tolist()))
    blocks = sel['blocks'].tolist()
    if not res or any(b not in res for b in blocks):
        return None
    pos = sel['pos']
    out = {}
    for key in ('fail_block', 'fail0', 'weight', 'conv', 'iters', 'cpu'):
        out[key] = analyze.cat(res, key, blocks)
    pred = np.concatenate([np.unpackbits(res[b]['pred'], axis=1, count=int(res[b]['k']), bitorder='little')
                           for b in blocks])
    out['p0'] = pred[:, 0]
    return {k: v[pos] for k, v in out.items()}, {k: v for k, v in out.items() if k != 'p0'}


def curve(score, fail, inR, N, F, rows_meta, event, r):
    """score: higher = more confident (kept first).  Returns rows."""
    nR = int(inR.sum())
    FR = int((fail & inR).sum())
    w = np.where(fail, 1.0, np.where(inR, (N - F) / max(nR - FR, 1), 0.0))
    order = np.argsort(score, kind='stable')          # least confident first
    cw = np.cumsum(w[order])
    cf = np.cumsum(fail[order].astype(float))
    rows = []
    for rf in REJ:
        target = rf * N
        k = int(np.searchsorted(cw, target, side='right')) if rf > 0 else 0
        rej_w = cw[k - 1] if k > 0 else 0.0
        rej_f = cf[k - 1] if k > 0 else 0.0
        kept = N - rej_w
        kf = F - rej_f
        P = kf / kept if kept > 0 else np.nan
        rows.append(dict(rows_meta, event=event, reject_target=rf, reject_actual=rej_w / N, kept_fail=int(round(kf)),
                         P_L_kept=P, LER_round_kept=analyze.per_round(P, r) if kept > 0 else np.nan,
                         suppression=(F / N) / P if P and P > 0 else np.inf))
    return rows


def main():
    soft_rows, tess_rows, swap_rows, ilp_rows, hybref_rows = [], [], [], [], []
    for fsel in sorted(glob.glob(os.path.join(CC, '*.sel.npz'))):
        stem = os.path.basename(fsel)[:-8]
        q = points.parse_stem(stem)
        r = q['rounds']
        sel = np.load(fsel)
        N = int(sel['N'])
        inR = sel['inR']
        fg = os.path.join(CC, stem + '.gap.npz')
        if os.path.exists(fg):
            g = np.load(fg)
            Wstar = g['W'].min(axis=2)                 # (S, 2)
            for dec in ['relay', 'relay1', 'bposd', 'bplsd', 'gari', 'gari8', 'tess', 'beam64', 'beam8']:
                ba = base_arrays(stem, dec, sel)
                if ba is None:
                    continue
                b, full = ba
                p0 = b['p0'].astype(int)
                wown = b['weight'] if not dec.startswith('gari') else np.full(len(p0), np.inf)
                wsame = np.minimum(Wstar[np.arange(len(p0)), p0], wown)
                wother = Wstar[np.arange(len(p0)), 1 - p0]
                delta = wother - wsame
                delta = np.where(np.isfinite(delta), delta, 1e3)
                meta = dict(code=q['n'], noise=q['model'], p=q['p'], decoder=dec, score='forced_gap', N=N)
                for event in ('fail0', 'fail_block'):
                    fail = b[event]
                    F = int(full[event].sum())
                    soft_rows += curve(delta, fail, inR, N, F, meta, event, r)
                # the same gap from one forced decoder only: 0 Tesseract (about 0.4 s per forced decode on
                # [[72,12,6]]), 1 BP-OSD-CS10 (about 0.03 s)
                for j, sname in ((0, 'forced_gap_tess'), (1, 'forced_gap_osd')):
                    Wj = g['W'][:, :, j]
                    wsj = np.minimum(Wj[np.arange(len(p0)), p0], wown)
                    dj = Wj[np.arange(len(p0)), 1 - p0] - wsj
                    dj = np.where(np.isfinite(dj), dj, 1e3)
                    for event in ('fail0', 'fail_block'):
                        soft_rows += curve(dj, b[event], inR, N, int(full[event].sum()), dict(meta, score=sname),
                                           event, r)
                    if j == 0:
                        d_tess = dj
                    else:
                        d_osd = dj
                # cascade: the cheap BP-OSD gap on every shot, the Tesseract gap only on the fraction f of shots
                # with the smallest BP-OSD gap (case-control weighted quantile); the others count as confident
                f0all = b['fail0']
                wcc = np.where(f0all, 1.0, np.where(inR, (N - int(full['fail0'].sum())) /
                                                    max(int(inR.sum()) - int((f0all & inR).sum()), 1), 0.0))
                o_ = np.argsort(d_osd, kind='stable')
                cw = np.cumsum(wcc[o_])
                for f in (0.03, 0.1):
                    k = int(np.searchsorted(cw, f * N))
                    cand = np.zeros(len(d_osd), dtype=bool)
                    cand[o_[:k]] = True
                    sc = np.where(cand, d_tess, 1e3 + d_osd)
                    for event in ('fail0', 'fail_block'):
                        soft_rows += curve(sc, b[event], inR, N, int(full[event].sum()),
                                           dict(meta, score='gap_cascade%d' % int(100 * f)), event, r)
                # free-score comparison on the same weighting (weight: lower = more confident)
                if not dec.startswith('gari'):
                    meta2 = dict(meta, score='weight')
                    for event in ('fail0', 'fail_block'):
                        soft_rows += curve(-b['weight'], b[event], inR, N, int(full[event].sum()), meta2, event, r)
                # swaps: shots where a lighter solution exists in the other logical-0 class
                lighter = wother < wsame - 1e-9
                fail0 = b['fail0']
                swapped_fail0 = np.where(lighter, ~fail0, fail0)
                wR = (N - int(full['fail0'].sum())) / max(int(inR.sum()) - int((fail0 & inR).sum()), 1)
                # failures after swapping: failures in S (weight 1) plus non-failures of R that swap into failure
                new_f = int((swapped_fail0 & fail0).sum()) + wR * float((swapped_fail0 & ~fail0 & inR).sum())
                swap_rows.append(dict(code=q['n'], noise=q['model'], p=q['p'], decoder=dec, N=N,
                                      fail0=int(full['fail0'].sum()), lighter_on_failures=int((lighter & fail0).sum()),
                                      lighter_on_R_nonfail=int((lighter & ~fail0 & inR).sum()),
                                      fail0_after_swap_est=new_f))
        # references decoded on S (failures first, then the random sample): ILP (exact MLE on the
        # memory-basis DEM), Tesseract and Relay-BP on the full DEM, ...
        refs = []
        for fr in sorted(glob.glob(os.path.join(CC, stem + '.ref_*.npz'))):
            refs.append((os.path.basename(fr)[len(stem) + 5:-4], np.load(fr)))
        if os.path.exists(os.path.join(CC, stem + '.ilp.npz')):
            refs.append(('ilp_mle', np.load(os.path.join(CC, stem + '.ilp.npz'))))
        for rname, t in refs:
            idx = t['ord']
            inU_all = sel['inU']
            U = int(inU_all.sum())
            dU = inU_all[idx]
            dRn = sel['inR'][idx] & ~dU
            u_complete = int(dU.sum()) == U
            fref, f0ref = t['fail_block'], t['fail0']
            nRn = int(dRn.sum())
            est = est0 = np.nan
            if u_complete and nRn > 0:
                est = int(fref[dU].sum()) + (N - U) * fref[dRn].sum() / nRn
                est0 = int(f0ref[dU].sum()) + (N - U) * f0ref[dRn].sum() / nRn
            for dec in ['relay', 'relay1', 'relay_alt', 'bposd', 'bplsd', 'gari', 'gari8', 'beam64', 'beam8', 'tess']:
                ba = base_arrays(stem, dec, sel)
                if ba is None:
                    continue
                b, full = ba
                fd, f0d = b['fail_block'][idx], b['fail0'][idx]
                tess_rows.append(dict(
                    code=q['n'], noise=q['model'], p=q['p'], decoder=dec, reference=rname, N=N, U=U,
                    ref_decoded=len(idx), ref_decoded_U=int(dU.sum()), ref_decoded_R_nonU=nRn,
                    dec_fail_total=int(full['fail_block'].sum()), dec_fail_in_decoded=int(fd.sum()),
                    ref_fail_in_decoded=int(fref.sum()), ref_fail_in_U=int(fref[dU].sum()),
                    ref_fail_in_R_nonU=int(fref[dRn].sum()), ref_fixes_dec_fail=int((fd & ~fref).sum()),
                    both_fail=int((fd & fref).sum()), ref_only_fail=int((fref & ~fd).sum()),
                    ref_fail_total_est=est, dec_fail0_total=int(full['fail0'].sum()), dec_fail0=int(f0d.sum()),
                    ref_fail0=int(f0ref.sum()), ref_fixes_dec_fail0=int((f0d & ~f0ref).sum()),
                    ref_only_fail0=int((f0ref & ~f0d).sum()), ref_fail0_total_est=est0,
                    ref_cpu_mean_s=float(np.asarray(t['cpu']).reshape(len(idx), -1).sum(axis=1).mean()),
                    ref_cpu_max_s=float(np.asarray(t['cpu']).reshape(len(idx), -1).sum(axis=1).max())))
                # escalation hybrid: decoder `dec` on every shot, the reference on the fraction eps of shots
                # with the most iterations (non-converged first).  Exact on U when the reference decoded all of U
                # (shots outside U have no failure of any base decoder; reference failures there are estimated
                # from its failure rate on the random sample outside U).
                if u_complete and nRn > 0 and dec in ('relay', 'gari', 'gari8', 'relay1'):
                    it_all = (~full['conv']).astype(float) * 1e6 + full['iters'].astype(float)
                    rng = np.random.default_rng(3)
                    order = np.lexsort((rng.random(N), -it_all))
                    posU = sel['pos'][idx][dU]
                    refU_fail = dict(zip(posU.tolist(), fref[dU].tolist()))
                    refU_fail0 = dict(zip(posU.tolist(), f0ref[dU].tolist()))
                    rate_out = fref[dRn].mean()
                    rate_out0 = f0ref[dRn].mean()
                    cpu_ref_out = np.asarray(t['cpu']).reshape(len(idx), -1).sum(axis=1)[dRn].mean()
                    cpuU = dict(zip(posU.tolist(), np.asarray(t['cpu']).reshape(len(idx), -1).sum(axis=1)[dU].tolist()))
                    for eps in (0.01, 0.03, 0.1):
                        esc = np.zeros(N, dtype=bool)
                        esc[order[:int(round(eps * N))]] = True
                        fb_h, f0_h = full['fail_block'].copy(), full['fail0'].copy()
                        for pidx in posU.tolist():
                            if esc[pidx]:
                                fb_h[pidx] = refU_fail[pidx]
                                f0_h[pidx] = refU_fail0[pidx]
                        isU = np.zeros(N, dtype=bool)
                        isU[sel['pos'][sel['inU']]] = True
                        n_out = int((esc & ~isU).sum())
                        cpu_esc = sum(cpuU[pi] for pi in posU.tolist() if esc[pi]) + n_out * cpu_ref_out
                        hybref_rows.append(dict(code=q['n'], noise=q['model'], p=q['p'], decoder=dec, N=N,
                                              hybrid_second=rname, escalate=eps,
                                              fail_block_hybrid=float(fb_h.sum() + n_out * rate_out),
                                              fail0_hybrid=float(f0_h.sum() + n_out * rate_out0),
                                              fail_block_first=int(full['fail_block'].sum()),
                                              cpu_ms_per_shot=1e3 * (full['cpu'].astype(float).mean() + cpu_esc / N)))
                if rname == 'ilp_mle' and len(idx) == len(sel['pos']) and dec != 'tess':
                    pm = t['pred'][:, 0].astype(int)
                    p0 = b['p0'][idx].astype(int)
                    dex = np.where(pm == p0, t['WF'] - t['W'], t['W'] - t['WF'])
                    inv = np.argsort(idx)
                    meta = dict(code=q['n'], noise=q['model'], p=q['p'], decoder=dec, score='exact_gap', N=N)
                    for event in ('fail0', 'fail_block'):
                        soft_rows += curve(dex[inv], b[event], inR, N, int(full[event].sum()), meta, event, r)
    for name, rows in (('soft_gap.csv', soft_rows), ('reference_audit.csv', tess_rows), ('swap.csv', swap_rows), ('hybrid_ref.csv', hybref_rows)):
        if not rows:
            continue
        with open(os.path.join(D, name), 'w', newline='') as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
            wr.writeheader()
            for row in rows:
                wr.writerow({k: ('%.6g' % v if isinstance(v, float) else v) for k, v in row.items()})
    print('soft', len(soft_rows), 'tess', len(tess_rows), 'swap', len(swap_rows))


if __name__ == '__main__':
    main()
