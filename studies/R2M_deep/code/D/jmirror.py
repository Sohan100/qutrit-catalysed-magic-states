"""Stim mirror circuits of the qubit side of a protosim PIR (spec Sec. 6), one per decoding sector.

    from post.mirror import build_mirror
    mX = build_mirror('protocols/out/set3_baseline_SD6_0.001.pir', 'X')   # X errors: Z-type detectors, obs Zbar
    mZ = build_mirror(..., 'Z')                                           # Z errors: X-type detectors, obs Xbar
    synd = mX.syndromes(det_values)      # det_values: (shots, ndet_pir) uint8 array of PIR detector values
    pred = mX.decode(synd)               # (shots,) predicted observable flips

The mirror has the qubit ops of the PIR (I and qutrit ops dropped), the qubit noise channels mapped one to one
(QDEP1/QDEP2/QXERR/QZERR), the qubit marginal of every HDEP2 as PAULI_CHANNEL_1(9p/35, 9p/35, 9p/35) on the
control, CQZ/CQX as stim feedback, and for the Z sector a Z_ERROR on the control of every CC with rate
q = (1/2) * (accumulated nontrivial error probability on its target qutrit since that qutrit's last correction
slot TI or last CC) -- the "control bit is measured" effect of spec Sec. 1, failure physics 2.

Sector Z (Z errors): every PIR Q detector tagged XS, as is.  Observable 0 = Xbar at the end (Pauli target).

Sector X (X errors), windowed.  The outer preparation fixes the Z gauge and the real-time decoders after an
upfront fan-out (REPMAJ + LUT2) correct relative to MAJ(preparation records).  An offline decoder that saw the
raw detectors would have to explain the events the corrections cause.  Instead the X sector decodes only the
window that starts at protocol['window_start'] (the correction tick for upfront blocks and set 1, the end of the
preparation for jit blocks): noise before the window is dropped, a noiseless MPP of every live Z check is the
reference at the window start, and the first window record of each check is compared with it.  In the data these
"virtual" detectors are  V = (window record) xor MAJ(preparation records)  for outer Z checks (gauge type) and
V = (window record) for checks with an absolute first detector (inner checks), both computed from the PIR detector
values along the check's chain (protocol['chains'], gauge invariant).  A boundary X_ERROR(p_boundary) on the outer
data at the window start stands for residual errors from before the window.  Observable 0 = sum_r Z_{col_r} at
tick t_ref[r] xor Zbar at the end, where t_ref[r] is the tick after which an X error on column qubit r no longer
flips the control parity of both gates (the correction tick for upfront blocks, the gate-2 fan-out of block r for
jit blocks).  With pred the decoder's prediction, the logical X exponent of the output is a = zbar . x_res xor pred.
"""
import json
import os
import sys

import numpy as np
import stim

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from core.ir import read_pir  # noqa: E402

QOPS = {'R', 'RX', 'H', 'X', 'Z', 'CX', 'CZ', 'M', 'MX'}
TNOISE_NONTRIVIAL = {'TDEP1': 1.0, 'TXERR': 1.0, 'TZERR': 1.0}


def _stem(p):
    return p[:-4] if p.endswith('.pir') else p


def load_protocol(pir_path):
    d = read_pir(pir_path)
    stem = _stem(pir_path)
    wmeta = json.load(open(stem + '.meta.json'))
    proto = wmeta.get('meta', {}).get('protocol', {})
    outer = json.load(open(stem + '.outer.json'))
    return d, wmeta, proto, outer


class SectorMirror:
    def __init__(self, sector, circuit, det_src, ndet_pir, chains_info, notes, det_class=None):
        self.det_class = det_class or []
        self.sector = sector
        self.circuit = circuit
        self.det_src = det_src            # per mirror detector: ('pir', id) or ('virt', id, key)
        self.ndet_pir = ndet_pir
        self.chains_info = chains_info    # key -> dict(chain=[...], gauge=bool)
        self.notes = notes
        self._dem = None
        self.decoder = None
        self.decoder_kind = None

    # ------------------------------------------------------------ syndromes
    def syndromes(self, detvals):
        """detvals: (shots, ndet_pir) 0/1 array of PIR detector values -> (shots, ndet_mirror) uint8."""
        detvals = np.asarray(detvals, dtype=np.uint8)
        S = detvals.shape[0]
        out = np.zeros((S, len(self.det_src)), dtype=np.uint8)
        cache = {}
        for j, src in enumerate(self.det_src):
            if src[0] == 'pir':
                out[:, j] = detvals[:, src[1]]
            elif src[0] in ('rej', 'lam'):
                out[:, j] = 0
            else:
                _, did, key = src
                info = self.chains_info[key]
                if key not in cache:
                    cache[key] = self._chain_values(detvals, info)
                xs, idx_of_det = cache[key]
                i = idx_of_det[did]
                v = xs[:, i].copy()
                if info['gauge']:
                    v ^= info['ref_fn'](xs)
                out[:, j] = v
        return out

    @staticmethod
    def _chain_values(detvals, info):
        """records of the chain relative to the gauge record (or absolute values for abs chains)."""
        chain = info['chain']
        S = detvals.shape[0]
        xs = np.zeros((S, len(chain)), dtype=np.uint8)
        idx = {}
        cur = np.zeros(S, dtype=np.uint8)
        for i, (did, stage, mode) in enumerate(chain):
            if mode == 'gauge':
                cur = np.zeros(S, dtype=np.uint8)
            elif mode == 'abs':
                cur = detvals[:, did].copy()
            elif mode == 'diff':
                cur = cur ^ detvals[:, did]
            xs[:, i] = cur
            if did >= 0:
                idx[did] = i
        return xs, idx

    # ------------------------------------------------------------ decoders
    def dem(self, decompose=True):
        if self._dem is None or self._dem[0] != decompose:
            dem = self.circuit.detector_error_model(decompose_errors=decompose, ignore_decomposition_failures=True,
                                                    approximate_disjoint_errors=True)
            self._dem = (decompose, dem)
        return self._dem[1]

    def graphlike_dem(self):
        """DEM restricted to errors whose components have <= 2 detectors and at least one detector."""
        dem = self.dem(True)
        clean = stim.DetectorErrorModel()
        dropped = 0.0
        ndrop = 0
        nsplit = 0
        for inst in dem.flattened():
            if inst.type == 'error':
                tg = inst.targets_copy()
                comps = [[]]
                for t in tg:
                    if t.is_separator():
                        comps.append([])
                    else:
                        comps[-1].append(t)
                if not any(t.is_relative_detector_id() for t in tg):
                    continue
                if any(sum(1 for t in comp if t.is_relative_detector_id()) > 2 for comp in comps):
                    # split by check class: outer Z checks (with the observable) | inner checks | others
                    dets, obs = set(), set()
                    for t in tg:
                        if t.is_relative_detector_id():
                            dets ^= {t.val}
                        elif t.is_logical_observable_id():
                            obs ^= {t.val}
                    parts = {}
                    for dd in sorted(dets):
                        parts.setdefault(self.det_class[dd] if dd < len(self.det_class) else 'other', []).append(dd)
                    if all(len(v) <= 2 for v in parts.values()) and parts:
                        order = sorted(parts, key=lambda k: 0 if k == 'outer' else 1)
                        newtg = []
                        for ci, cl in enumerate(order):
                            if ci:
                                newtg.append(stim.target_separator())
                            newtg += [stim.target_relative_detector_id(dd) for dd in parts[cl]]
                            if ci == 0:
                                newtg += [stim.target_logical_observable_id(o) for o in sorted(obs)]
                        clean.append(stim.DemInstruction('error', inst.args_copy(), newtg))
                        nsplit += 1
                        continue
                    dropped += inst.args_copy()[0]
                    ndrop += 1
                    continue
            clean.append(inst)
        self.notes['graphlike_dropped'] = dict(count=ndrop, total_probability=dropped, split=nsplit)
        return clean

    def make_matching(self):
        import pymatching
        self.decoder = pymatching.Matching.from_detector_error_model(self.graphlike_dem())
        self.decoder_kind = 'pymatching'
        return self

    def make_bposd(self, max_iter=50, osd_order=10, bp_method='minimum_sum', osd_method='osd_cs'):
        from ldpc import BpOsdDecoder
        H, L, pri = dem_matrices(self.dem(False))
        self._H, self._L = H, L
        self.decoder = BpOsdDecoder(H, error_channel=list(pri), max_iter=max_iter, bp_method=bp_method,
                                    osd_method=osd_method, osd_order=osd_order)
        self.decoder_kind = 'bposd'
        return self

    def decode(self, synd):
        synd = np.asarray(synd, dtype=np.uint8)
        if self.decoder_kind == 'pymatching':
            pred = self.decoder.decode_batch(synd)
            return np.asarray(pred, dtype=np.uint8)[:, 0]
        if self.decoder_kind == 'bposd':
            out = np.zeros(synd.shape[0], dtype=np.uint8)
            Lcsr = self._L.tocsr()
            for i in range(synd.shape[0]):
                if not synd[i].any():
                    continue
                e = self.decoder.decode(synd[i])
                out[i] = (Lcsr @ e)[0] % 2
            return out
        raise RuntimeError('no decoder; call make_matching() or make_bposd()')


def dem_matrices(dem):
    """(H detectors x errors, L observables x errors, priors) as scipy csc matrices from a stim DEM."""
    from scipy.sparse import csc_matrix
    rows, cols, lrows, lcols, pri = [], [], [], [], []
    j = 0
    for inst in dem.flattened():
        if inst.type != 'error':
            continue
        p = inst.args_copy()[0]
        dets = set()
        obs = set()
        for t in inst.targets_copy():
            if t.is_relative_detector_id():
                dets ^= {t.val}
            elif t.is_logical_observable_id():
                obs ^= {t.val}
        if not dets and not obs:
            continue
        for dd in dets:
            rows.append(dd); cols.append(j)
        for o in obs:
            lrows.append(o); lcols.append(j)
        pri.append(min(max(p, 1e-15), 0.5 - 1e-9))
        j += 1
    H = csc_matrix((np.ones(len(rows), dtype=np.uint8), (rows, cols)), shape=(dem.num_detectors, j))
    L = csc_matrix((np.ones(len(lrows), dtype=np.uint8), (lrows, lcols)), shape=(max(1, dem.num_observables), j))
    return H, L, np.array(pri)


# ---------------------------------------------------------------------------------------------------------------
def build_mirror(pir_path, sector, cat_z='auto', boundary_p='auto', window=True, reject_windows=None, lam_det=False,
                 tref=None, lam_soft=0.0, split_obs=False, rej_mode='drop'):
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
    assert sector in ('X', 'Z', 'J')
    JOINT = (sector == 'J')
    if JOINT:
        sector = 'X'   # build as the X mirror, keep the Z-type detectors too (D_outer, joint DEM)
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
            if sector == 'Z' and 'XS' not in tags:
                continue
            if sector == 'X' and JOINT and 'XS' in tags:
                c.append('DETECTOR', [stim.target_rec(pir2m[r] - nrec_m) for cf, r in ins['terms']])
                det_src.append(('pirZ', did))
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
    # end observables
    if sector == 'X':
        c.append('OBSERVABLE_INCLUDE', [stim.target_z(q) for q in zbar], 0)
        if JOINT:
            c.append('OBSERVABLE_INCLUDE', [stim.target_x(q) for q in xbar], 1)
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
        if src[0] in ('rej', 'lam', 'pirZ'):
            det_class.append(src[0])
            continue
        key = det_key.get(src[1], (None,))[0]
        if key is None:
            det_class.append('flag' if 'FLAG' in det_tags[src[1]] else 'other')
        else:
            det_class.append({'Z': 'outer', 'I': 'inner', 'X': 'x'}.get(key.split('|')[0], 'other'))
    return SectorMirror(sector, c, det_src, len(det_tick), chains_info, notes, det_class)


def check_mirror(m):
    """Determinism check: the DEM builds (stim raises on non-deterministic detectors/observables)."""
    dem = m.circuit.detector_error_model(decompose_errors=False, approximate_disjoint_errors=True)
    return dict(ndet=dem.num_detectors, nerr=dem.num_errors, nobs=dem.num_observables)


if __name__ == '__main__':
    for path in sys.argv[1:]:
        for s in 'XZ':
            m = build_mirror(path, s)
            print(path, s, check_mirror(m), m.notes)


# ---------------------------------------------------------------------------------------------------------------
# Complementary gap (main session).  Every component of the graphlike DEM that flips the observable must have
# exactly one detector (a boundary edge, true when the logical representative lies on the matching boundary);
# it is rerouted to a virtual detector L.  The min-weight solutions with L = 0 and L = 1 are the best corrections
# in the two logical classes; the prediction is the lighter class and the gap is their weight difference (dB).
def _gap_dem(m, drop_dets=(), lam_idx=None):
    """Gap DEM with the observable moved onto boundary edges.  Each error's net symptom is used when it is graphlike
    (<= 2 detectors), stim's components otherwise.  The observable O is replaced by O' = O + sum_{d in T} D_d with T
    chosen (BFS over the 2-detector edges) so that no 2-detector edge flips O'; every O'-flipping edge is then a
    boundary edge and is rerouted to the virtual node L.  Edges that conflict with the assignment (odd observable
    cycles in the bulk) are dropped and counted.  Returns (dem, nd, nbad, pbad, T, twins) with T the detector set.

    lam_idx (main session): index of the lambda virtual detector.  Every mechanism whose net symptom contains lambda
    is left out of the graph and recorded as a twin of the lambda-free edge with the same other detectors:
    twins[key] = list of (p, obs) with key the sorted tuple of the other detectors (1 or 2 of them).  Accepted shots
    have lambda = 0, so a decoding history may use lambda mechanisms only in even number; decode_gap applies them as
    paired swaps of edges of the matched solutions."""
    import collections
    drop = set(drop_dets)
    g = m.graphlike_dem()
    nd = g.num_detectors
    edges = []                  # (p, dets tuple, obs bit)
    twins = collections.defaultdict(list)
    lam_dropped = [0, 0.0]
    for inst in g.flattened():
        if inst.type != 'error':
            continue
        comps = [[]]
        for t in inst.targets_copy():
            if t.is_separator():
                comps.append([])
            else:
                comps[-1].append(t)
        if drop and any(t.is_relative_detector_id() and t.val in drop for comp in comps for t in comp):
            continue
        net_d, net_o = set(), set()
        for comp in comps:
            for t in comp:
                if t.is_relative_detector_id():
                    net_d ^= {t.val}
                elif t.is_logical_observable_id():
                    net_o ^= {t.val}
        p = inst.args_copy()[0]
        if lam_idx is not None and lam_idx in net_d:
            key = tuple(sorted(net_d - {lam_idx}))
            if 1 <= len(key) <= 2:
                twins[key].append((p, 1 if net_o else 0))
            else:
                lam_dropped[0] += 1
                lam_dropped[1] += p
            continue
        if len(net_d) <= 2:
            if not net_d:
                continue
            edges.append((p, tuple(sorted(net_d)), 1 if net_o else 0))
        else:
            for comp in comps:
                ds = tuple(sorted(t.val for t in comp if t.is_relative_detector_id()))
                ob = 1 if any(t.is_logical_observable_id() for t in comp) else 0
                if ds:
                    edges.append((p, ds, ob))
    adj = collections.defaultdict(list)
    for i, (p, ds, ob) in enumerate(edges):
        if len(ds) == 2:
            adj[ds[0]].append((ds[1], ob))
            adj[ds[1]].append((ds[0], ob))
    tbit = {}
    for s0 in range(nd):
        if s0 in tbit:
            continue
        tbit[s0] = 0
        dq = collections.deque([s0])
        while dq:
            u = dq.popleft()
            for v, ob in adj[u]:
                if v not in tbit:
                    tbit[v] = tbit[u] ^ ob
                    dq.append(v)
    out = stim.DetectorErrorModel()
    nbad, pbad = 0, 0.0
    for p, ds, ob in edges:
        if len(ds) == 2:
            o2 = ob ^ tbit[ds[0]] ^ tbit[ds[1]]
            if o2:
                nbad += 1
                pbad += p
                continue
            out.append(stim.DemInstruction('error', [p], [stim.target_relative_detector_id(x) for x in ds]))
        else:
            o2 = ob ^ tbit[ds[0]]
            tg = [stim.target_relative_detector_id(ds[0])]
            if o2:
                tg.append(stim.target_relative_detector_id(nd))
            out.append(stim.DemInstruction('error', [p], tg))
    out.append(stim.DemInstruction('detector', [], [stim.target_relative_detector_id(nd)]))
    T = np.array([tbit.get(dd, 0) for dd in range(nd)], dtype=np.uint8)
    # merge twins with the same key and observable (independent mechanisms: p = p1 + p2 - 2 p1 p2)
    tw = {}
    for key, lst in twins.items():
        byo = {}
        for p, o in lst:
            q = byo.get(o, 0.0)
            byo[o] = q + p - 2 * q * p
        tw[key] = sorted(byo.items())
    m.notes['gap_lambda'] = dict(twin_keys=len(tw), dropped_count=lam_dropped[0], dropped_p=lam_dropped[1])
    return out, nd, nbad, pbad, T, tw


def make_gap_matching(m, drop_dets=()):
    import pymatching
    lam_idx = None
    for j, src in enumerate(m.det_src):
        if src[0] == 'lam':
            lam_idx = j
    dem, nd, nbad, bad, T, tw = _gap_dem(m, drop_dets, lam_idx=lam_idx)
    m.notes['gap_nonboundary_obs_components'] = dict(count=nbad, total_probability=bad)
    m.gap_decoder = pymatching.Matching.from_detector_error_model(dem)
    m.gap_nd = nd
    m.gap_T = T
    m.gap_lam = lam_idx
    # twins as swap options: key -> list of (natural-log weight of the twin, its observable O)
    import math
    m.gap_twins = {}
    for key, lst in tw.items():
        opts = []
        for o, p in lst:
            p = min(max(p, 1e-300), 0.5 - 1e-12)
            opts.append((math.log((1 - p) / p), o))
        m.gap_twins[key] = opts
    return nbad


def _edge_info(m, u, v):
    """(key, weight, O value) of a matched edge of the gap graph (v = -1 boundary, v = nd the L node)."""
    nd = m.gap_nd
    if v < 0 or v == nd:
        if u == nd:
            u, v = v, u
        ed = m.gap_decoder.get_boundary_edge_data(int(u)) if v < 0 else m.gap_decoder.get_edge_data(int(u), int(v))
        oprime = 1 if v == nd else 0
        return (int(u),), ed['weight'], oprime ^ int(m.gap_T[u])
    if u == nd:
        u, v = v, u
        ed = m.gap_decoder.get_edge_data(int(u), int(v))
        return (int(u),), ed['weight'], 1 ^ int(m.gap_T[u])
    ed = m.gap_decoder.get_edge_data(int(u), int(v))
    a, b = sorted((int(u), int(v)))
    return (a, b), ed['weight'], int(m.gap_T[a]) ^ int(m.gap_T[b])


def _swap_candidates(m, X, w, oclass, maxedges=6):
    """Best weights per O class reachable from one matched solution by an even number of twin swaps.
    X: gap-graph syndrome row (with the L node set), w: its matching weight, oclass: O class of the solution."""
    import itertools
    best = {oclass: w}
    edges = m.gap_decoder.decode_to_edges_array(X)
    opts = []
    for u, v in edges:
        key, we, oe = _edge_info(m, int(u), int(v))
        tw = m.gap_twins.get(key)
        if not tw:
            continue
        opts.append([(wt - we, ot ^ oe) for wt, ot in tw])
    if len(opts) < 2:
        return best
    opts = opts[:maxedges]
    n = len(opts)
    for k in range(2, n + 1, 2):
        for sub in itertools.combinations(range(n), k):
            for choice in itertools.product(*[opts[i] for i in sub]):
                dw = sum(c[0] for c in choice)
                do = 0
                for c in choice:
                    do ^= c[1]
                cl = oclass ^ do
                val = w + dw
                if val < best.get(cl, float('inf')):
                    best[cl] = val
    return best


def decode_gap(m, synd):
    """synd: (shots, ndet_mirror) -> (pred (shots,) uint8, gap_db (shots,) float)."""
    import math
    synd = np.asarray(synd, dtype=np.uint8)
    S = synd.shape[0]
    X = np.zeros((S, m.gap_nd + 1), dtype=np.uint8)
    X[:, :m.gap_nd] = synd
    _, w0 = m.gap_decoder.decode_batch(X, return_weights=True)
    X1 = X.copy()
    X1[:, m.gap_nd] = 1
    _, w1 = m.gap_decoder.decode_batch(X1, return_weights=True)
    w0 = np.asarray(w0, dtype=float)
    w1 = np.asarray(w1, dtype=float)
    sT = ((synd.astype(np.int64) @ m.gap_T.astype(np.int64)) % 2).astype(np.uint8)
    if getattr(m, 'gap_twins', None):
        # lambda-aware refinement: per O class the best weight over the two matched solutions and their paired
        # twin swaps (an even number of lambda mechanisms)
        bw = np.zeros((S, 2))
        for i in range(S):
            best = {}
            for Xr, wv, k in ((X[i], w0[i], 0), (X1[i], w1[i], 1)):
                oc = int(k ^ sT[i])
                for cl, val in _swap_candidates(m, Xr, wv, oc).items():
                    if val < best.get(cl, float('inf')):
                        best[cl] = val
            bw[i, 0] = best.get(0, float('inf'))
            bw[i, 1] = best.get(1, float('inf'))
        pred = (bw[:, 1] < bw[:, 0]).astype(np.uint8)
        gap = np.abs(bw[:, 1] - bw[:, 0]) * 10.0 / math.log(10.0)
        return pred, gap
    pred = (w1 < w0).astype(np.uint8)
    # O = O' + sum_{d in T} D_d
    pred ^= sT
    gap = np.abs(w1 - w0) * 10.0 / math.log(10.0)
    return pred, gap
