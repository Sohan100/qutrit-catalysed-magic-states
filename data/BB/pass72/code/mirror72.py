"""Joint stim mirror of the native [[72,12,6]] pass: one circuit and one detector error model for both bases.

This is post/mirror.py's build_mirror with the X-sector settings that post/softbb.py uses for set 2 (no window,
rejection windows 'layers', observable referenced to gate 1, lambda as a virtual qubit with prior q) and the
Z-sector settings (catalyst noise folded onto the controls, Xbar observable) merged into one circuit, so that one
decoder sees every detector and every correlated X/Z mechanism:

  * qubit ops of the PIR, its qubit noise channels one to one (QDEP1, QDEP2, QXERR, QZERR) and the qubit marginal of
    every HDEP2 as PAULI_CHANNEL_1(9p/35, 9p/35, 9p/35) on the control;
  * catalyst noise folded onto the controls (cat_z='auto' of post/mirror.py): a Z_ERROR on the control of every CC
    with rate 1/2 times the nontrivial error probability accumulated on its target qutrit since its last CC or TI;
  * rejection windows (post/mirror.py reject_windows='layers'): X components on column qubit r from the first
    fan-out CNOT of its layer to its own last CC (a partial control flip that the catalyst detects) are left out,
    also on X-check ancillas that would carry them there;
  * lambda (post/mirror.py lam_det): a noiseless virtual qubit collects Z of column qubit r at the end of its gate-1
    window and at the start of its gate-2 window, X_ERROR(q) on it, and one detector on its final value (0 in every
    accepted shot: a single-gate flip is invisible to the outer code but changes lambda);
  * detectors: every PIR detector of type Q tagged ZS or XS (outer checks, copy flags), then lambda;
  * observable 0 (X errors): Z of column qubit r at the first fan-out of its gate-1 layer (tref 'g1') xor Zbar at
    the end, so the logical X exponent of the output is a = zbar . fx xor (prediction of observable 0);
    observable 1 (Z errors): Xbar at the end, b = xbar . fz xor (prediction of observable 1).

    from mirror72 import JointMirror
    M = JointMirror(pir, q)            # M.circuit, M.dem() (decompose_errors=False), M.typ (1 = X-type detector)
    syn = M.syndromes(D)               # D: (shots, ndet_pir) 0/1 PIR detector values -> (shots, M.nd) uint8
"""
import math
import os
import sys

import numpy as np
import stim

PROTOSIM = '@QCAT_ROOT@/root/home/claude/work/protosim'
if PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)
from post.mirror import load_protocol  # noqa: E402

QOPS = {'R', 'RX', 'H', 'X', 'Z', 'CX', 'CZ', 'M', 'MX'}
PC2 = ['IX', 'IY', 'IZ', 'XI', 'XX', 'XY', 'XZ', 'YI', 'YX', 'YY', 'YZ', 'ZI', 'ZX', 'ZY', 'ZZ']


class JointMirror:
    def __init__(self, pir_path, lam_soft, cat_z='auto'):
        d, wmeta, proto, outer = load_protocol(pir_path)
        self.pir = pir_path
        self.lam_soft = float(lam_soft)
        tick_orig = wmeta['tick_orig']
        ntick = len(tick_orig)
        det_tick = wmeta['det_tick']
        det_tags = wmeta['det_tags']
        self.ndet_pir = len(det_tick)

        def first_compiled(t_orig):
            for k in range(ntick):
                if tick_orig[k] >= t_orig:
                    return k
            return ntick

        data = outer['data_ids']
        col_ids = [data[q] for q in outer['column']]
        zbar, xbar = outer['zbar'], outer['xbar']
        self.zbar_pos = [data.index(q) for q in zbar]
        self.xbar_pos = [data.index(q) for q in xbar]
        nctrl = int(proto.get('nctrl', 1))
        D = int(math.ceil(math.log2(nctrl))) if nctrl > 1 else 0
        # observable reference at gate 1 (tref='g1')
        t_ref = {int(L['r']): int(L['t0']) - D for L in proto['layers'] if int(L['gate']) == 0}
        k_ref = {r: first_compiled(t) for r, t in t_ref.items()}
        # rejection windows ('layers') and lambda points at the window edges
        cc_ticks = {}
        kk = -1
        for ins in d['instrs']:
            if ins['op'] == 'TICK':
                kk = ins['tick']
                continue
            if ins['op'] == 'CC':
                tg = ins['targets']
                for i in range(0, len(tg), 3):
                    cc_ticks.setdefault(tg[i + 1], []).append(kk)
        rejw, lam_pts = {}, {}
        for L in proto['layers']:
            r = int(L['r'])
            q = col_ids[r]
            k0 = first_compiled(int(L.get('tf', int(L['t0']) - D)))
            kcc0, kcc1 = first_compiled(int(L['t0'])), first_compiled(int(L['t1']))
            mine = [k for k in cc_ticks.get(q, []) if kcc0 <= k < kcc1]
            k1 = (max(mine) + 1) if mine else kcc0
            rejw.setdefault(r, []).append((k0, k1))
            lam_pts.setdefault(k1 if int(L['gate']) == 0 else k0, []).append(r)
        self.rejw, self.lam_pts, self.k_ref = rejw, lam_pts, k_ref
        # X-check ancillas whose later CNOT in the same round targets a column qubit inside its window
        xanc = set(outer.get('xanc_ids', []))
        col_r = {q: r for r, q in enumerate(col_ids)}
        anc_hits, anc_resets = {}, {}
        kk = -1
        for ins in d['instrs']:
            op = ins['op']
            if op == 'TICK':
                kk = ins['tick']
                continue
            if op in ('CX', 'CZ'):
                tg = ins['targets']
                for a_, b_ in zip(tg[0::2], tg[1::2]):
                    for anc_, dq in (((a_, b_), (b_, a_)) if op == 'CZ' else ((a_, b_),)):
                        if anc_ in xanc and dq in col_r:
                            anc_hits.setdefault(anc_, []).append((kk, col_r[dq]))
            elif op in ('R', 'RX', 'M', 'MX'):
                for q_ in ins['targets']:
                    if q_ in xanc:
                        anc_resets.setdefault(q_, []).append(kk)

        def forbidden(q, k):
            r = col_r.get(q)
            if r is not None:
                for k0, k1 in rejw.get(r, []):
                    if k0 <= k < k1:
                        return True
            if q in anc_hits:
                nxt = min([t for t in anc_resets.get(q, []) if t > k], default=10 ** 9)
                for kh, r2 in anc_hits[q]:
                    if k < kh < nxt:
                        for k0, k1 in rejw.get(r2, []):
                            if k0 <= kh < k1:
                                return True
            return False

        lam_q = int(wmeta['nqubits']) + 7
        c = stim.Circuit()
        nrec = 0
        pir2m = {}
        det_src = []
        typ = []
        acc = {}
        hm = 9.0 / 35.0
        k = -1
        in_block = False
        for ins in d['instrs']:
            op = ins['op']
            if op == 'OFFLINE_BEGIN':
                in_block = True
                continue
            if op == 'OFFLINE_END':
                in_block = False
                continue
            if in_block or ins.get('block') is not None:
                continue
            if op == 'TICK':
                k = ins['tick']
                c.append('TICK')
                for r in lam_pts.get(k, []):
                    c.append('CX', [col_ids[r], lam_q])
                pa = [col_ids[r] for r, kr in k_ref.items() if kr == k]
                if pa:
                    c.append('OBSERVABLE_INCLUDE', [stim.target_z(q) for q in pa], 0)
                continue
            if op in QOPS:
                c.append(op, ins['targets'])
                if op in ('M', 'MX'):
                    for r in ins['recs']:
                        pir2m[r] = nrec
                        nrec += 1
                continue
            if op in ('CQZ', 'CQX'):
                for rec, q in ins['pairs']:
                    c.append('CZ' if op == 'CQZ' else 'CX', [stim.target_rec(pir2m[rec] - nrec), q])
                continue
            if op == 'CC':
                tg = ins['targets']
                for i in range(0, len(tg), 3):
                    q_, t_ = tg[i + 1], tg[i + 2]
                    if cat_z:
                        rate = min(0.5, 0.5 * acc.get(t_, 0.0)) if cat_z == 'auto' else float(cat_z)
                        if rate > 0:
                            c.append('Z_ERROR', [q_], rate)
                    acc[t_] = 0.0
                continue
            if op == 'TI':
                for t_ in ins['targets']:
                    acc[t_] = 0.0
                continue
            if op in ('QDEP1', 'QXERR', 'QZERR', 'QDEP2', 'HDEP2'):
                p = ins['rate']
                tg = ins['targets']
                qs = tg[0::2] if op == 'HDEP2' else tg
                if any(forbidden(q, k) for q in qs):
                    if op == 'QDEP1':
                        for q in tg:
                            if forbidden(q, k):
                                c.append('Z_ERROR', [q], p / 3)
                            else:
                                c.append('DEPOLARIZE1', [q], p)
                    elif op == 'QXERR':
                        keep = [q for q in tg if not forbidden(q, k)]
                        if keep:
                            c.append('X_ERROR', keep, p)
                    elif op == 'QZERR':
                        c.append('Z_ERROR', tg, p)
                    elif op == 'QDEP2':
                        for i in range(0, len(tg), 2):
                            a_, b_ = tg[i], tg[i + 1]
                            fa, fb = forbidden(a_, k), forbidden(b_, k)
                            if not (fa or fb):
                                c.append('DEPOLARIZE2', [a_, b_], p)
                                continue
                            probs = [p / 15 if ((not fa or pp[0] in 'IZ') and (not fb or pp[1] in 'IZ')) else 0.0
                                     for pp in PC2]
                            c.append('PAULI_CHANNEL_2', [a_, b_], probs)
                    else:
                        m_ = hm * p
                        for i in range(0, len(tg), 2):
                            q_ = tg[i]
                            if forbidden(q_, k):
                                c.append('Z_ERROR', [q_], m_)
                            else:
                                c.append('PAULI_CHANNEL_1', [q_], [m_, m_, m_])
                        for t_ in tg[1::2]:
                            acc[t_] = acc.get(t_, 0.0) + 32.0 / 35.0 * p
                    continue
                if op == 'QDEP1':
                    c.append('DEPOLARIZE1', tg, p)
                elif op == 'QXERR':
                    c.append('X_ERROR', tg, p)
                elif op == 'QZERR':
                    c.append('Z_ERROR', tg, p)
                elif op == 'QDEP2':
                    c.append('DEPOLARIZE2', tg, p)
                else:
                    m_ = hm * p
                    c.append('PAULI_CHANNEL_1', tg[0::2], [m_, m_, m_])
                    for t_ in tg[1::2]:
                        acc[t_] = acc.get(t_, 0.0) + 32.0 / 35.0 * p
                continue
            if op in ('TDEP1', 'TXERR', 'TZERR'):
                for t_ in ins['targets']:
                    acc[t_] = acc.get(t_, 0.0) + ins['rate']
                continue
            if op == 'TDEP2':
                for t_ in ins['targets']:
                    acc[t_] = acc.get(t_, 0.0) + 72.0 / 80.0 * ins['rate']
                continue
            if op == 'DET':
                if ins['kind'] != 'Q':
                    continue
                tags = ins['tags']
                if 'XS' not in tags and 'ZS' not in tags:
                    continue
                c.append('DETECTOR', [stim.target_rec(pir2m[r] - nrec) for cf, r in ins['terms']])
                det_src.append(int(ins['id']))
                typ.append(1 if 'XS' in tags else 0)
                continue
        # lambda
        c.append('X_ERROR', [lam_q], self.lam_soft)
        c.append('M', [lam_q])
        nrec += 1
        c.append('DETECTOR', [stim.target_rec(-1)])
        det_src.append(-1)
        typ.append(0)
        c.append('OBSERVABLE_INCLUDE', [stim.target_z(q) for q in zbar], 0)
        c.append('OBSERVABLE_INCLUDE', [stim.target_x(q) for q in xbar], 1)
        self.circuit = c
        self.det_src = np.array(det_src, dtype=np.int64)
        self.typ = np.array(typ, dtype=np.int8)
        self.nd = len(det_src)
        self.lam_idx = self.nd - 1
        self._dem = None

    def dem(self):
        if self._dem is None:
            self._dem = self.circuit.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
        return self._dem

    def syndromes(self, D):
        """D: (shots, ndet_pir) 0/1 PIR detector values -> (shots, nd) uint8 (lambda column 0)."""
        D = np.asarray(D, dtype=np.uint8)
        out = np.zeros((D.shape[0], self.nd), dtype=np.uint8)
        sel = self.det_src >= 0
        out[:, sel] = D[:, self.det_src[sel]]
        return out

    def frame_obs(self, fx, fz):
        """observable parts of the final data frame: a0 = zbar . fx, b0 = xbar . fz (mod 2)."""
        a0 = np.asarray(fx)[:, self.zbar_pos].sum(axis=1) % 2
        b0 = np.asarray(fz)[:, self.xbar_pos].sum(axis=1) % 2
        return a0.astype(np.uint8), b0.astype(np.uint8)


def dem_matrices(dem):
    """(H csc nd x ne, L csc nobs x ne, priors) of every DEM error with at least one detector, plus the list of
    detector-free errors that flip an observable (undetectable logical mechanisms: must be empty)."""
    from scipy.sparse import csc_matrix
    rows, cols, lrows, lcols, pri, bad = [], [], [], [], [], []
    j = 0
    for inst in dem.flattened():
        if inst.type != 'error':
            continue
        dets, obs = set(), set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets ^= {t.val}
            elif t.is_logical_observable_id():
                obs ^= {t.val}
        p = inst.args_copy()[0]
        if not dets:
            if obs:
                bad.append((p, sorted(obs)))
            continue
        for dd in dets:
            rows.append(dd)
            cols.append(j)
        for o in obs:
            lrows.append(o)
            lcols.append(j)
        pri.append(p)
        j += 1
    H = csc_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)), shape=(dem.num_detectors, j))
    L = csc_matrix((np.ones(len(lrows), dtype=np.uint8), (lrows, lcols)), shape=(dem.num_observables, j))
    return H, L, np.array(pri), bad


if __name__ == '__main__':
    import time
    pir, q = sys.argv[1], float(sys.argv[2])
    t0 = time.time()
    M = JointMirror(pir, q)
    dem = M.dem()
    H, L, pri, bad = dem_matrices(dem)
    print('detectors %d (X-type %d, Z-type %d), errors %d, observables %d, undetectable logical errors %d, %.1fs' % (
        M.nd, int(M.typ.sum()), int((M.typ == 0).sum()), H.shape[1], dem.num_observables, len(bad),
        time.time() - t0))
