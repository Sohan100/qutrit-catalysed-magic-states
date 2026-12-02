"""build_mirror of post/mirror.py (copied 2026-10-08, agent G3) with one extra option: final=False leaves out the
outer FINAL detectors (the ideal final round) and the end observable, so that a growth circuit can be appended.  The
mirror also keeps pir2m (PIR record -> mirror record) and nrec_m.  With final=True the circuit is identical to the
production one (checked by joint.py).  Everything else is imported from the production module."""
import numpy as np
import stim

import common  # noqa: F401
from core.ir import read_pir  # noqa: F401
from post.mirror import SectorMirror, load_protocol, QOPS, TNOISE_NONTRIVIAL  # noqa: F401


def build_mirror(pir_path, sector, cat_z='auto', boundary_p='auto', window=True, reject_windows=None, lam_det=False,
                 tref=None, lam_soft=0.0, split_obs=False, rej_mode='drop', final=True):
    # rej_mode (main session): 'drop' removes the X components on a column qubit inside its rejection windows;
    # 'mark' keeps them and adds one virtual detector per window (a noiseless virtual qubit collects Z of the column
    # qubit at the window start and end), so that pairs of such errors that cancel inside a window stay in the model
    # (post/liftgap.py treats these detectors as constraints).  With reject_windows='keep' the merged window is split
    # into the gate-1 layer window, the between-gates window and the gate-2 layer window.
    # main session: tref='g1' references the X-sector observable to gate 1 (Z of column qubit r at the first fan-out
    # CX of its gate-1 layer): the output's logical flip equals the parity of gate-1 control flips, whatever gate 2
    # did, so this observable is exact also when a single-gate flip is accepted.  lam_soft = probability that the
    # catalyst's lambda verdict is wrong (masked by catalyst errors at the end), added as X_ERROR on the lambda qubit.
    """reject_windows: None, 'auto' (protocol['rej_windows']) or {r: (t_start, t_end)} in original ticks.  For the X
    sector, a noiseless MPP of Z on column qubit r at the start of t_start and t_end and a virtual detector on their
    XOR mark the X errors on that qubit inside the window (they always end in a rejection, so the gap decoder drops
    every mechanism that touches such a detector).  det_src entries ('rej', r) have value 0 in syndromes()."""
    d, wmeta, proto, outer = load_protocol(pir_path)
    sector = sector.upper()
    assert sector in ('X', 'Z')
    tick_orig = wmeta['tick_orig']
    ntick = len(tick_orig)
    det_tick = wmeta['det_tick']
    det_tags = wmeta['det_tags']
    det_kind = wmeta['det_kind']
    p_noise = float(wmeta['noise'].get('p', 0.0)) if isinstance(wmeta.get('noise'), dict) else 0.0

    def first_compiled(t_orig):
        for k in range(ntick):
            if tick_orig[k] >= t_orig:
                return k
        return ntick

    data = outer['data_ids']
    HZ = np.array(outer['HZ'], dtype=np.uint8)
    col_ids = [data[q] for q in outer['column']]
    zbar = outer['zbar']
    xbar = outer['xbar']
    chains = proto.get('chains', {})
    # detector -> (chain key, index) and chain infos
    det_key = {}
    chains_info = {}
    for key, ch in chains.items():
        gauge = len(ch) > 0 and ch[0][2] == 'gauge'
        prep_idx = [i for i, e in enumerate(ch) if e[1] == 'OPREP']
        info = dict(chain=ch, gauge=gauge, prep_idx=prep_idx)

        def ref_fn(xs, prep_idx=prep_idx):
            if not prep_idx:
                return np.zeros(xs.shape[0], dtype=np.uint8)
            sub = xs[:, prep_idx]
            cnt = sub.sum(axis=1)
            npr = len(prep_idx)
            maj = (2 * cnt > npr).astype(np.uint8)
            tie = (2 * cnt == npr)
            maj[tie] = sub[tie, -1]
            return maj
        info['ref_fn'] = ref_fn
        chains_info[key] = info
        for i, e in enumerate(ch):
            if e[0] >= 0:
                det_key[e[0]] = (key, i)
    # window
    k_w = 0
    if sector == 'X' and window and proto.get('window_start') is not None:
        k_w = first_compiled(int(proto['window_start']))
    t_ref = {int(r): int(t) for r, t in proto.get('t_ref', {}).items()}
    if tref == 'g1':
        import math as _m
        _n = int(proto.get('nctrl', 1))
        _D = int(_m.ceil(_m.log2(_n))) if _n > 1 else 0
        t_ref = {int(L['r']): int(L['t0']) - _D for L in proto.get('layers', []) if int(L['gate']) == 0}
    k_ref = {r: first_compiled(t) for r, t in t_ref.items()}
    # checks live at the window start that need an MPP reference: keys whose chain has records before and after
    blocks = proto.get('blocks_ids', {})
    if boundary_p == 'auto':
        boundary_p = p_noise
    c = stim.Circuit()
    nrec_m = 0
    pir2m = {}                 # PIR record index -> mirror record index (qubit records)
    det_src = []
    last_k = -1
    k = -1
    in_block = False
    ref_rec = {}               # chain key -> mirror record of the MPP reference
    acc = {}                   # qutrit -> accumulated nontrivial error probability (Z sector channel)
    qz_rate = []
    hdep_marg = 9.0 / 35.0
    pending_mpp = (sector == 'X' and k_w > 0)
    window_keys = []
    if pending_mpp:
        # every chain with a detector at or after the window and a record before it
        for key, info in chains_info.items():
            ch = info['chain']
            idx_in = [i for i, e in enumerate(ch) if e[0] >= 0 and det_tick[e[0]] >= k_w]
            if not idx_in:
                continue
            i0 = idx_in[0]
            if i0 == 0:
                continue
            # the first window detector compares with a pre-window record
            e0 = ch[i0]
            if e0[2] != 'diff':
                continue
            if 'XS' in det_tags[e0[0]]:
                continue
            window_keys.append((key, i0))

    def mpp_targets(key):
        parts = key.split('|')
        if parts[0] == 'Z':
            a = int(parts[1])
            qs = [data[q] for q in np.flatnonzero(HZ[a])]
        elif parts[0] == 'I':
            r, kk = int(parts[1]), int(parts[2])
            bq = proto['blocks_ids'][str(r)] if isinstance(proto.get('blocks_ids'), dict) else proto['blocks_ids'][r]
            qs = [bq[kk], bq[kk + 1]]
        else:
            raise KeyError(key)
        tg = []
        for i, q in enumerate(qs):
            if i:
                tg.append(stim.target_combiner())
            tg.append(stim.target_z(q))
        return tg

    rejw = {}                  # r -> list of (k0, k1) compiled-tick windows where X on column qubit r is forbidden
    rejw_mark = {}             # r -> list of (k0, k1) windows marked with a virtual detector (rej_mode='mark')
    lam_override = None
    if sector == 'X' and reject_windows in ('layers', 'keep'):
        # main session: X on column qubit r from the first fan-out CX of its layer to its own last CC makes only part
        # of the layer's controls wrong, a C-hat on part of the catalyst code that the catalyst detects; these
        # components are removed.  The lambda points move to the window edges: after the gate-1 window and at the
        # start of the gate-2 window (= t_ref for jit blocks), so X errors between them are the single-gate flips.
        import math as _m
        D = int(_m.ceil(_m.log2(max(1, int(proto.get('nctrl', 1)))))) if int(proto.get('nctrl', 1)) > 1 else 0
        cc_ticks = {}
        kk_ = -1
        for ins in d['instrs']:
            if ins['op'] == 'TICK':
                kk_ = ins['tick']
                continue
            if ins['op'] == 'CC':
                tg = ins['targets']
                for i in range(0, len(tg), 3):
                    cc_ticks.setdefault(tg[i + 1], []).append(kk_)
        lam_override = {}
        for L in proto.get('layers', []):
            r = int(L['r'])
            q = col_ids[r]
            k0 = first_compiled(int(L.get('tf', int(L['t0']) - D)))
            kcc0, kcc1 = first_compiled(int(L['t0'])), first_compiled(int(L['t1']))
            mine = [kk for kk in cc_ticks.get(q, []) if kcc0 <= kk < kcc1]
            k1 = (max(mine) + 1) if mine else kcc0
            rejw.setdefault(r, []).append((k0, k1))
            lam_override.setdefault(k1 if int(L['gate']) == 0 else k0, []).append(r)
        if reject_windows == 'keep':
            # keep_copy designs (main session): an X on column qubit r anywhere from its gate-1 fan-out to its own
            # last gate-2 CC makes the kept copy disagree with the column in gate 2 (or in gate 1): one window
            if rej_mode == 'mark':
                # the two layer windows stay forbidden (an X there is a partial flip, also in pairs that straddle a
                # CC); the between-gates window is marked (pairs that cancel before gate 2 are harmless)
                rejw = {r: sorted(w) for r, w in rejw.items()}
                rejw_mark = {r: [(w[0][1], w[-1][0])] for r, w in rejw.items()}
                rejw = {r: [w[0], w[-1]] for r, w in rejw.items()}
            else:
                rejw = {r: [(min(a for a, _ in w), max(b for _, b in w))] for r, w in rejw.items()}
    elif sector == 'X' and reject_windows:
        rw = proto.get('rej_windows', {}) if reject_windows == 'auto' else reject_windows
        for r, (t0, t1) in rw.items():
            if t0 is None or t1 is None:
                continue
            rejw[int(r)] = [(first_compiled(int(t0)), first_compiled(int(t1)))]
    # X-check ancillas whose later gate in the same round targets a column qubit inside its window: an X error on
    # the ancilla before that gate propagates to the column qubit, so it is forbidden too
    xanc = set(outer.get('xanc_ids', []))
    col_r = {q: r for r, q in enumerate(col_ids)}
    anc_hits = {}              # ancilla -> sorted list of (compiled tick, r) of its gates onto column qubits
    anc_resets = {}            # ancilla -> sorted list of compiled ticks of its resets / measurements
    if rejw:
        kk_ = -1
        for ins in d['instrs']:
            op = ins['op']
            if op == 'TICK':
                kk_ = ins['tick']
                continue
            if op in ('CX', 'CZ'):
                tg = ins['targets']
                for a_, b_ in zip(tg[0::2], tg[1::2]):
                    for anc_, dq in ((a_, b_), (b_, a_)) if op == 'CZ' else ((a_, b_),):
                        if anc_ in xanc and dq in col_r:
                            anc_hits.setdefault(anc_, []).append((kk_, col_r[dq]))
            elif op in ('R', 'RX', 'M', 'MX'):
                for q_ in ins['targets']:
                    if q_ in xanc:
                        anc_resets.setdefault(q_, []).append(kk_)

    # lambda detector (X sector): a noiseless virtual qubit collects Z of column qubit r right after its gate-1
    # layer and right before its gate-2 layer; its final value is the parity of single-gate control flips, i.e. of
    # the C_L insertions that the catalyst final check sees (lambda = 1 in every accepted shot -> value 0)
    lam_pts = {}
    lam_q = None
    if sector == 'X' and lam_det:
        lay = proto.get('layers', [])
        nq_all = int(wmeta['nqubits'])
        lam_q = nq_all + 7
        if lam_override is not None:
            lam_pts = lam_override
        else:
            for L in lay:
                r = int(L['r'])
                if int(L['gate']) == 0:
                    lam_pts.setdefault(first_compiled(int(L['t1'])), []).append(r)
                else:
                    lam_pts.setdefault(first_compiled(int(L['t0'])), []).append(r)

    # mark mode: virtual qubits per window
    rej_q = []                 # (r, widx, k0, k1, virtual qubit)
    if rej_mode == 'mark' and rejw_mark:
        base_q = int(wmeta['nqubits']) + 20
        for r, wins in sorted(rejw_mark.items()):
            for wi, (k0, k1) in enumerate(wins):
                rej_q.append((r, wi, k0, k1, base_q + len(rej_q)))
    rej_at = {}
    for (r, wi, k0, k1, vq) in rej_q:
        rej_at.setdefault(k0, []).append((r, vq))
        rej_at.setdefault(k1, []).append((r, vq))

    def forbidden(q, kk):
        for r, wins in rejw.items():
            if col_ids[r] != q:
                continue
            for k0, k1 in wins:
                if k0 <= kk < k1:
                    return True
        if q in anc_hits:
            nxt = min([t for t in anc_resets.get(q, []) if t > kk], default=10 ** 9)
            for kh, r in anc_hits[q]:
                if kk < kh < nxt and r in rejw:
                    for k0, k1 in rejw[r]:
                        if k0 <= kh < k1:
                            return True
        return False

    PC2 = ['IX', 'IY', 'IZ', 'XI', 'XX', 'XY', 'XZ', 'YI', 'YX', 'YY', 'YZ', 'ZI', 'ZX', 'ZY', 'ZZ']

    split_k1 = None
    if split_obs and sector == 'X':
        # first compiled tick after the reset (RX) of every column qubit
        last_reset = -1
        kk_ = -1
        for ins in d['instrs']:
            if ins['op'] == 'TICK':
                kk_ = ins['tick']
                continue
            if ins['op'] in ('RX', 'R') and any(q in col_ids for q in ins['targets']):
                last_reset = max(last_reset, kk_)
        split_k1 = last_reset + 1
        # in SI1000 an RX is R then H: skip to after the H on the column qubits as well
        kk_ = -1
        for ins in d['instrs']:
            if ins['op'] == 'TICK':
                kk_ = ins['tick']
                continue
            if ins['op'] == 'H' and kk_ >= last_reset and any(q in col_ids for q in ins['targets']):
                split_k1 = max(split_k1, kk_ + 1)
                break

    def insert_tick_start(kk):
        nonlocal nrec_m
        if split_k1 is not None and kk == split_k1:
            c.append('OBSERVABLE_INCLUDE', [stim.target_z(q) for q in zbar], 1)
        for r in lam_pts.get(kk, []):
            c.append('CX', [col_ids[r], lam_q])
        for r, vq in rej_at.get(kk, []):
            c.append('CX', [col_ids[r], vq])
        # Pauli observable references
        if sector == 'X':
            pa = [col_ids[r] for r, kr in k_ref.items() if kr == kk]
            if pa:
                c.append('OBSERVABLE_INCLUDE', [stim.target_z(q) for q in pa], 0)
        if sector == 'X' and kk == k_w and k_w > 0:
            for key, i0 in window_keys:
                c.append('MPP', mpp_targets(key))
                ref_rec[key] = nrec_m
                nrec_m += 1
            if boundary_p and boundary_p > 0:
                c.append('X_ERROR', list(data), boundary_p)

    started = set()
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
            insert_tick_start(k)
            started.add(k)
            continue
        noisy_ok = (sector == 'Z') or (k >= k_w)
        if op in QOPS:
            tg = ins['targets']
            c.append(op, tg)
            if op in ('M', 'MX'):
                for r in ins['recs']:
                    pir2m[r] = nrec_m
                    nrec_m += 1
            continue
        if op in ('CQZ', 'CQX'):
            for rec, q in ins['pairs']:
                mi = pir2m[rec]
                c.append('CZ' if op == 'CQZ' else 'CX', [stim.target_rec(mi - nrec_m), q])
            continue
        if op == 'CC':
            tg = ins['targets']
            if sector == 'Z' and cat_z:
                for i in range(0, len(tg), 3):
                    r_, q_, t_ = tg[i], tg[i + 1], tg[i + 2]
                    if cat_z == 'auto':
                        rate = min(0.5, 0.5 * acc.get(t_, 0.0))
                    else:
                        rate = float(cat_z)
                    if rate > 0:
                        c.append('Z_ERROR', [q_], rate)
                    qz_rate.append(rate)
                    acc[t_] = 0.0
            continue
        if op == 'TI':
            for t_ in ins['targets']:
                acc[t_] = 0.0
            continue
        if op in ('QDEP1', 'QXERR', 'QZERR', 'QDEP2', 'HDEP2'):
            if not noisy_ok:
                continue
            p = ins['rate']
            tg = ins['targets']
            if rejw and any(forbidden(q, k) for q in (tg[0::2] if op == 'HDEP2' else tg)):
                # X errors on a column qubit inside its rejection window never occur in accepted shots: keep only
                # the components that leave I or Z on that qubit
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
                        probs = []
                        for pp in PC2:
                            okp = (not fa or pp[0] in 'IZ') and (not fb or pp[1] in 'IZ')
                            probs.append(p / 15 if okp else 0.0)
                        c.append('PAULI_CHANNEL_2', [a_, b_], probs)
                else:
                    m_ = hdep_marg * p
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
                qs = tg[0::2]
                m = hdep_marg * p
                c.append('PAULI_CHANNEL_1', qs, [m, m, m])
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
            did = ins['id']
            tags = ins['tags']
            if not final and 'FINAL' in tags:
                continue
            if sector == 'Z' and 'XS' not in tags:
                continue
            if sector == 'X':
                if 'XS' in tags or 'ZS' not in tags:
                    continue
                if det_tick[did] < k_w:
                    continue
            key_i = det_key.get(did)
            virt = False
            if sector == 'X' and k_w > 0 and key_i is not None:
                key, i = key_i
                if (key, i) in window_keys:
                    virt = True
            if virt:
                # window record vs MPP reference
                win_rec = max(r for cf, r in ins['terms'])     # the newer record
                c.append('DETECTOR', [stim.target_rec(pir2m[win_rec] - nrec_m),
                                      stim.target_rec(ref_rec[key] - nrec_m)])
                det_src.append(('virt', did, key))
            else:
                c.append('DETECTOR', [stim.target_rec(pir2m[r] - nrec_m) for cf, r in ins['terms']])
                det_src.append(('pir', did))
            continue
        # everything else (qutrit ops, links, RTDEC, CATLOGICAL, T detectors) is not part of the mirror
    for (r, wi, k0, k1, vq) in rej_q:
        c.append('M', [vq])
        nrec_m += 1
        c.append('DETECTOR', [stim.target_rec(-1)])
        det_src.append(('rej', r, wi))
    if lam_q is not None:
        if lam_soft and lam_soft > 0:
            c.append('X_ERROR', [lam_q], float(lam_soft))
        c.append('M', [lam_q])
        nrec_m += 1
        c.append('DETECTOR', [stim.target_rec(-1)])
        det_src.append(('lam', -1, None))
    # end observables (G3: with final=False the caller appends its own end observable after the growth)
    if not final:
        pass
    elif sector == 'X':
        c.append('OBSERVABLE_INCLUDE', [stim.target_z(q) for q in zbar], 0)
        if split_obs:
            # main session: observable 1 = Zbar right after the data resets XOR Zbar at the end (homological part of
            # observable 0; its membrane starts on the time boundary).  The Zbar-at-start term is inserted at the
            # first compiled tick after the last data reset (split_k1).
            c.append('OBSERVABLE_INCLUDE', [stim.target_z(q) for q in zbar], 1)
    else:
        c.append('OBSERVABLE_INCLUDE', [stim.target_x(q) for q in xbar], 0)
    notes = dict(sector=sector, window_compiled_tick=k_w, k_ref=k_ref, boundary_p=boundary_p,
                 n_virtual=sum(1 for s in det_src if s[0] == 'virt'), ndet=len(det_src),
                 cat_z_mean=float(np.mean(qz_rate)) if qz_rate else 0.0)
    det_class = []
    for src in det_src:
        if src[0] in ('rej', 'lam'):
            det_class.append(src[0])
            continue
        key = det_key.get(src[1], (None,))[0]
        if key is None:
            det_class.append('flag' if 'FLAG' in det_tags[src[1]] else 'other')
        else:
            det_class.append({'Z': 'outer', 'I': 'inner', 'X': 'x'}.get(key.split('|')[0], 'other'))
    m_ = SectorMirror(sector, c, det_src, len(det_tick), chains_info, notes, det_class)
    m_.pir2m = dict(pir2m)
    m_.nrec_m = nrec_m
    return m_


