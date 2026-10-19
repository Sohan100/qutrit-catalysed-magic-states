"""Circuits for exact-T simulation of GSJ magic state cultivation.

Builds GSJ's S-proxy circuits (end-to-end and inject+cultivate), adds GSJ's noise exactly as GSJ's
tools/make_circuits does, and locates every T gate:

* uniform (css gate set): every S / S_DAG instruction is a T / T_DAG proxy.
* SI1000 (GSJ's transpiled cz gate set): the transpiler fuses each proxy into a single-qubit rotation G.
  We recover G = U_after * S^{+-1} * U_before from the css gate sequence of the same qubit gap
  (the transpiler never moves a rotation across an operation on the same qubit) and check it with
  stim tableau algebra.  The T is then a noiseless virtual rotation inside G and G keeps its noise.

The result is a "stream": a list of items
    ('op', stim.CircuitInstruction, tick)          ordinary instruction (gates, noise, annotations)
    ('T', loc, qubit, sign, layer)                 T (sign=+1) or T_DAG (sign=-1) location
    ('L', layer)                                    end of T layer `layer` (frame peek point)
from which we derive the frame-simulation circuit segments and the exact-simulation program.
"""
import sys
import collections
import functools

import numpy as np
import stim

import os as _os
GSJ_SRC = _os.environ.get('GSJ_SRC') or _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), '..', '..', 'gsj', 'src')
if GSJ_SRC not in sys.path:
    sys.path.insert(0, GSJ_SRC)
import cultiv  # noqa: E402
import gen  # noqa: E402

ANNOT = ('DETECTOR', 'OBSERVABLE_INCLUDE', 'QUBIT_COORDS', 'SHIFT_COORDS', 'TICK')
NOISE = ('DEPOLARIZE1', 'DEPOLARIZE2', 'X_ERROR', 'Y_ERROR', 'Z_ERROR', 'PAULI_CHANNEL_1', 'PAULI_CHANNEL_2')


# ----------------------------------------------------------------------------------------------
# GSJ circuits
# ----------------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=None)
def gsj_css(kind, d1):
    """Noiseless css-gate-set S-proxy circuit (flattened)."""
    if kind == 'e2e':
        c = cultiv.make_end2end_cultivation_circuit(dcolor=d1, dsurface=15, basis='Y', r_growing=d1, r_end=5,
                                                    inject_style='unitary')
    elif kind == 'ic':
        c = cultiv.make_inject_and_cultivate_circuit(dcolor=d1, inject_style='unitary', basis='Y')
    else:
        raise ValueError(kind)
    return c.flattened()


@functools.lru_cache(maxsize=None)
def gsj_base(kind, d1, noise):
    """The noiseless circuit that GSJ's noise model is applied to (css circuit or its cz transpilation)."""
    c = gsj_css(kind, d1)
    if noise == 'uniform':
        return c
    if noise == 'SI1000':
        return gen.transpile_to_z_basis_interaction_circuit(c).flattened()
    raise ValueError(noise)


def gsj_noisy(kind, d1, noise, p):
    """GSJ's noisy S-proxy circuit, exactly as tools/make_circuits builds it."""
    base = gsj_base(kind, d1, noise)
    if noise == 'uniform':
        nm = gen.NoiseModel.uniform_depolarizing(p)
    else:
        nm = gen.NoiseModel.si1000(p)
    return nm.noisy_circuit_skipping_mpp_boundaries(base).flattened()


# ----------------------------------------------------------------------------------------------
# single-qubit Clifford helpers
# ----------------------------------------------------------------------------------------------
@functools.lru_cache(maxsize=None)
def _tab(name):
    return stim.Tableau.from_named_gate(name)


@functools.lru_cache(maxsize=None)
def _name_of_key():
    out = {}
    for g in stim.gate_data().values():
        if g.is_single_qubit_gate and g.is_unitary:
            t = g.tableau
            out[(str(t.x_output(0)), str(t.z_output(0)))] = g.name
    assert len(out) == 24
    return out


def tab_name(t):
    """stim gate name of a single-qubit Clifford tableau."""
    return _name_of_key()[(str(t.x_output(0)), str(t.z_output(0)))]


def compose(names):
    """Tableau of the time-ordered sequence of single-qubit gate names (first applied first)."""
    t = _tab('I')
    for n in names:
        t = t.then(_tab(n))
    return t


def is_1q_unitary(name):
    g = stim.gate_data(name)
    return g.is_single_qubit_gate and g.is_unitary


# ----------------------------------------------------------------------------------------------
# per-qubit event sequences (for matching css gaps with transpiled gaps)
# ----------------------------------------------------------------------------------------------
def _css_events(c):
    """Per-qubit event lists of the css circuit converted the way GSJ's transpiler converts it.

    events[q] = list of ('op', kind) / ('rot', name, tproxy) where tproxy = (inst_index, target_pos) or None.
    """
    ev = collections.defaultdict(list)
    for k, inst in enumerate(c):
        n = inst.name
        if n in ANNOT or n in NOISE:
            continue
        ts = inst.targets_copy()
        if n == 'CX':
            for j in range(0, len(ts), 2):
                a, b = ts[j].value, ts[j + 1].value
                ev[a].append(('op', 'CZ'))
                ev[b] += [('rot', 'H', None), ('op', 'CZ'), ('rot', 'H', None)]
        elif n == 'CZ':
            for j in range(0, len(ts), 2):
                ev[ts[j].value].append(('op', 'CZ'))
                ev[ts[j + 1].value].append(('op', 'CZ'))
        elif n == 'M':
            for t in ts:
                ev[t.value].append(('op', 'M'))
        elif n == 'MX':
            for t in ts:
                ev[t.value] += [('rot', 'H', None), ('op', 'M'), ('rot', 'H', None)]
        elif n == 'R':
            for t in ts:
                ev[t.value].append(('op', 'R'))
        elif n == 'RX':
            for t in ts:
                ev[t.value] += [('op', 'R'), ('rot', 'H', None)]
        elif n == 'MPP':
            for t in ts:
                if not t.is_combiner:
                    ev[t.value].append(('op', 'MPP'))
        elif is_1q_unitary(n):
            for j, t in enumerate(ts):
                tp = (k, j) if n in ('S', 'S_DAG') else None
                ev[t.value].append(('rot', n, tp))
        else:
            raise NotImplementedError(str(inst))
    return ev


def _cz_events(ct):
    ev = collections.defaultdict(list)
    for k, inst in enumerate(ct):
        n = inst.name
        if n in ANNOT or n in NOISE:
            continue
        ts = inst.targets_copy()
        if n == 'CZ':
            for t in ts:
                ev[t.value].append(('op', 'CZ'))
        elif n in ('M', 'R', 'MPP'):
            for t in ts:
                if not t.is_combiner:
                    ev[t.value].append(('op', n))
        elif is_1q_unitary(n):
            for j, t in enumerate(ts):
                ev[t.value].append(('rot', n, (k, j)))
        else:
            raise NotImplementedError(str(inst))
    return ev


def _gaps(events):
    """Split an event list into gaps between ops: list of (list_of_rot_events)."""
    gaps = [[]]
    ops = []
    for e in events:
        if e[0] == 'op':
            ops.append(e[1])
            gaps.append([])
        else:
            gaps[-1].append(e)
    return ops, gaps


def si1000_t_decomposition(kind, d1, noisy_ct):
    """Locate the T proxies inside GSJ's transpiled (and noisy) circuit.

    Returns dict {(inst_index_in_noisy_ct, target_pos): dict(qubit, sign, before, after, fused, css_loc)}
    and a report list of strings.
    """
    c = gsj_css(kind, d1)
    ev_c = _css_events(c)
    ev_t = _cz_events(noisy_ct)
    out = {}
    report = []
    n_t_css = 0
    for q in sorted(set(ev_c) | set(ev_t)):
        ops_c, gaps_c = _gaps(ev_c.get(q, []))
        ops_t, gaps_t = _gaps(ev_t.get(q, []))
        if ops_c != ops_t:
            raise AssertionError(f'op sequence mismatch on qubit {q}')
        for gi, (gc, gt) in enumerate(zip(gaps_c, gaps_t)):
            tps = [k for k, e in enumerate(gc) if e[2] is not None]
            prod_c = compose([e[1] for e in gc])
            prod_t = compose([e[1] for e in gt])
            if not tps:
                if prod_c != prod_t:
                    # Allowed only when the transpiler dropped a rotation before a reset (or at the tail).
                    nxt = ops_c[gi] if gi < len(ops_c) else None
                    if nxt not in ('R', None):
                        raise AssertionError(f'gap product mismatch on qubit {q} gap {gi} next op {nxt}')
                continue
            assert len(tps) == 1, f'two T proxies in one gap on qubit {q}'
            n_t_css += 1
            k = tps[0]
            sname = gc[k][1]
            u_before = compose([e[1] for e in gc[:k]])
            u_after = compose([e[1] for e in gc[k + 1:]])
            fused_proxy = u_before.then(_tab(sname)).then(u_after)
            if fused_proxy != prod_t:
                raise AssertionError(f'decomposition does not reproduce the fused gate on qubit {q}')
            if len(gt) == 0:
                raise AssertionError(f'T proxy on qubit {q} fused into the identity (gate vanished)')
            # all rotation instructions of this transpiled gap must sit in one tick; we replace them all.
            locs = [e[2] for e in gt]
            out[locs[0]] = dict(qubit=q, sign=+1 if sname == 'S' else -1, before=tab_name(u_before),
                                after=tab_name(u_after), fused=[e[1] for e in gt], extra_locs=locs[1:],
                                css_loc=gc[k][2])
            report.append(f'q{q:4d} gap{gi:3d}: transpiled {"*".join(e[1] for e in gt):12s} = '
                          f'{tab_name(u_after)} . {"T" if sname == "S" else "T_DAG"} . {tab_name(u_before)}')
    return out, report, n_t_css


# ----------------------------------------------------------------------------------------------
# the annotated stream
# ----------------------------------------------------------------------------------------------
def build_stream(kind, d1, noise, p):
    """Annotated noisy stream (see module doc).  p = 0 gives the same stream without noise channels.

    Returns (stream, info) with info = dict(T=list of (loc, qubit, sign, layer), layers=list of lists of loc,
    report=..., noisy_gsj=the GSJ noisy S-proxy circuit).
    """
    pp = p if p > 0 else 1e-3  # build with noise to keep instruction layout, strip later if p == 0
    noisy = gsj_noisy(kind, d1, noise, pp)
    report = []
    if noise == 'SI1000':
        tmap, rep, n_css = si1000_t_decomposition(kind, d1, noisy)
        report += rep
        extra = {loc for v in tmap.values() for loc in v['extra_locs']}
    else:
        tmap, extra = {}, set()
    # Classically controlled T of the d1 = 5 check (see d5_check_feedback): its orientation needs the feedback
    # records, so it cannot come before the measurement of the last of them.  GSJ's transpiler merges some of
    # these T's into rotations scheduled earlier (SI1000 only).  For those we keep the fused Clifford
    # U_after U_before (and its noise) where it is, and apply the T as a noiseless virtual rotation about
    # U_after Z U_after^dag right after the moment of the last feedback record (same gap, no other operation on
    # the qubit in between, asserted).
    late = {}
    late_report = []
    if noise == 'SI1000' and d1 == 5:
        fb = d5_check_feedback(kind, d1)
        css = gsj_css(kind, d1)
        css_proxy = [kk for kk, ii in enumerate(css) if ii.name in ('S', 'S_DAG')]
        d5_css = set(css_proxy[-2:])
        # moment of every record and moments of every operation per qubit in the noisy transpiled circuit
        rec_tick = []
        op_ticks = collections.defaultdict(list)
        tk = 0
        for k, inst in enumerate(noisy):
            if inst.name == 'TICK':
                tk += 1
                continue
            if inst.name in ANNOT or inst.name in NOISE:
                continue
            for tt in inst.targets_copy():
                if not tt.is_combiner and (tt.is_qubit_target or tt.is_x_target or tt.is_y_target or tt.is_z_target):
                    op_ticks[tt.value].append(tk)
            if stim.gate_data(inst.name).produces_measurements:
                rec_tick += [tk] * len(inst.target_groups())
        tk = 0
        inst_tick = []
        for k, inst in enumerate(noisy):
            inst_tick.append(tk)
            if inst.name == 'TICK':
                tk += 1
        for key, d in tmap.items():
            if d['css_loc'][0] not in d5_css:
                continue
            q = d['qubit']
            R = fb['R'][q]
            if not R:
                continue
            t1 = inst_tick[key[0]]
            tm = rec_tick[max(R)]
            if t1 <= tm:
                nxt = [x for x in op_ticks[q] if x > t1]
                assert not nxt or nxt[0] > tm, f'no room to delay the controlled T on qubit {q}'
                ua = _tab(d['after'])
                late[key] = dict(qubit=q, sign=d['sign'], before=tab_name(ua.inverse()), after=d['after'],
                                 fused_now=tab_name(_tab(d['before']).then(ua)), tick=tm + 0.5,
                                 extra_locs=d['extra_locs'], css_loc=d['css_loc'])
                late_report.append(f'q{q}: T moved from moment {t1} to after moment {tm} (feedback record {max(R)})')
    report += late_report
    # Pass 1: assign tick index to each instruction, collect T items per tick.
    stream = []
    tick = 0
    T = []
    for k, inst in enumerate(noisy):
        n = inst.name
        if n == 'TICK':
            stream.append(('op', inst, tick))
            tick += 1
            continue
        if noise == 'uniform' and n in ('S', 'S_DAG'):
            for j, t in enumerate(inst.targets_copy()):
                stream.append(('T', None, t.value, +1 if n == 'S' else -1, tick))
            continue
        if noise == 'SI1000' and is_1q_unitary(n):
            keep = []
            for j, t in enumerate(inst.targets_copy()):
                if (k, j) in late:
                    d = late[(k, j)]
                    assert d['qubit'] == t.value
                    if d['fused_now'] != 'I':
                        stream.append(('op', stim.CircuitInstruction(d['fused_now'], [t.value]), tick))
                    stream.append(('Tfused', d, d['tick']))
                elif (k, j) in tmap:
                    d = tmap[(k, j)]
                    assert d['qubit'] == t.value
                    stream.append(('Tfused', d, tick))
                elif (k, j) in extra:
                    pass  # second half of a composite rotation: already accounted for in its Tfused item
                else:
                    keep.append(t)
            if keep:
                stream.append(('op', stim.CircuitInstruction(n, keep, inst.gate_args_copy()), tick))
            continue
        stream.append(('op', inst, tick))
    # Pass 2: within each tick that has T items, keep every item in its original order, put U_before at the
    # position of its fused gate, and right after the last T item of the tick emit the T layer, the layer
    # marker and all U_after gates.  Ops on different qubits of one moment commute, and GSJ's noise model
    # puts every noise channel of a moment after all of its operations (asserted below), so the frame at the
    # marker is exactly the frame in front of every T of the layer.
    by_tick = collections.defaultdict(list)
    for it in stream:
        by_tick[it[-1]].append(it)
    ticks = sorted(by_tick)
    out = []
    layer = 0
    loc = 0
    for tk in ticks:
        items = by_tick[tk]
        tpos = [i for i, it in enumerate(items) if it[0] in ('T', 'Tfused')]
        if not tpos:
            out += [it[:2] for it in items]
            continue
        last = tpos[-1]
        t_items, after_ops = [], []
        for i, it in enumerate(items):
            if it[0] == 'op':
                if i < last:
                    assert it[1].name not in NOISE, 'noise channel in front of a T inside a moment'
                out.append(it[:2])
            elif it[0] == 'T':
                t_items.append((it[2], it[3]))
            else:
                d = it[1]
                if d['before'] != 'I':
                    out.append(('op', stim.CircuitInstruction(d['before'], [d['qubit']])))
                t_items.append((d['qubit'], d['sign']))
                if d['after'] != 'I':
                    after_ops.append(('op', stim.CircuitInstruction(d['after'], [d['qubit']])))
            if i == last:
                for (q, s) in t_items:
                    out.append(('T', loc, q, s, layer))
                    T.append((loc, q, s, layer))
                    loc += 1
                out.append(('L', layer))
                layer += 1
                out += after_ops
    if p == 0:
        out2 = []
        for it in out:
            if it[0] == 'op':
                inst = it[1]
                if inst.name in NOISE:
                    continue
                if stim.gate_data(inst.name).produces_measurements and inst.gate_args_copy():
                    inst = stim.CircuitInstruction(inst.name, inst.targets_copy(), [])
                out2.append(('op', inst))
            else:
                out2.append(it)
        out = out2
    layers = collections.defaultdict(list)
    for (lc, q, s, ly) in T:
        layers[ly].append(lc)
    info = dict(T=T, layers=[layers[i] for i in range(len(layers))], report=report, noisy_gsj=noisy,
                detector_fix=[])
    if d1 == 5:
        out, info['detector_fix'] = t_world_detector_fix(out, kind, d1, len(T))
    return out, info


def t_world_detector_fix(stream, kind, d1, nT):
    """T-world version of the detectors that compare the d = 5 cat-check outcome with its S-proxy prediction.

    With S proxies the outcome of the d = 5 check follows the logical X frame left by the growth (random superdense
    gauge outcomes, Z-basis records between the two checks), and GSJ's detector includes those records.  With real T
    gates the check orientation follows that frame (classically controlled T, see d5_check_feedback) and the outcome
    no longer depends on it, so these Z-basis records are removed from every detector that contains the cat-check
    record.  Returns (new stream, list of (detector index, old records, new records))."""
    c = gsj_css(kind, d1)
    recs, _, _ = measurement_info(c)
    kinds = [r[0] for r in recs]
    # record counts (css circuit, same records in both gate sets) at the last d = 3 proxy and the d = 5 S_DAG layer
    m = 0
    proxy_m = []
    for inst in c:
        if inst.name in ('S', 'S_DAG'):
            proxy_m.append((inst.name, m))
        elif inst.name not in ANNOT and inst.name not in NOISE and stim.gate_data(inst.name).produces_measurements:
            m += len(inst.target_groups())
    assert proxy_m[-2][0] == 'S_DAG' and proxy_m[-1][0] == 'S'
    m3 = proxy_m[-3][1]
    m5 = proxy_m[-2][1]
    cat = m5  # first record after the d = 5 S_DAG layer is the cat-check root
    assert kinds[cat] == 'MX', kinds[cat]
    out = []
    m = 0
    det_index = 0
    fixes = []
    for it in stream:
        if it[0] == 'op':
            inst = it[1]
            if inst.name == 'DETECTOR':
                absr = [m + tt.value for tt in inst.targets_copy()]
                if cat in absr:
                    drop = {r for r in absr if m3 <= r < m5 and kinds[r] == 'M'}
                    if drop:
                        new = [r for r in absr if r not in drop]
                        fixes.append((det_index, sorted(absr), sorted(new)))
                        inst = stim.CircuitInstruction('DETECTOR', [stim.target_rec(r - m) for r in new],
                                                       inst.gate_args_copy())
                det_index += 1
                out.append(('op', inst))
                continue
            if inst.name not in ANNOT and inst.name not in NOISE and stim.gate_data(inst.name).produces_measurements:
                m += len(inst.target_groups())
        out.append(it)
    return out, fixes


def stream_to_circuit(stream, t_mode='identity'):
    """Concatenate stream ops into one stim circuit.  t_mode: 'identity' drops T's, 'proxy' writes S/S_DAG."""
    c = stim.Circuit()
    for it in stream:
        if it[0] == 'op':
            c.append(it[1])
        elif it[0] == 'T' and t_mode == 'proxy':
            c.append('S' if it[3] > 0 else 'S_DAG', [it[2]])
    return c


def stream_segments(stream):
    """Frame circuit segments split at T-layer markers (T's removed)."""
    segs = [stim.Circuit()]
    for it in stream:
        if it[0] == 'op':
            segs[-1].append(it[1])
        elif it[0] == 'L':
            segs.append(stim.Circuit())
    return segs


# ----------------------------------------------------------------------------------------------
# measurement bookkeeping, observables
# ----------------------------------------------------------------------------------------------
def measurement_info(circuit):
    """List of (name, targets) per measurement record, and observable record lists (absolute)."""
    recs = []
    obs = collections.defaultdict(list)
    dets = []
    for inst in circuit.flattened():
        n = inst.name
        if n == 'OBSERVABLE_INCLUDE':
            obs[int(inst.gate_args_copy()[0])] += [len(recs) + t.value for t in inst.targets_copy()]
        elif n == 'DETECTOR':
            dets.append([len(recs) + t.value for t in inst.targets_copy()])
        elif n in ANNOT or n in NOISE:
            continue
        elif stim.gate_data(n).produces_measurements:
            if n == 'MPP':
                for g in inst.target_groups():
                    recs.append(('MPP', tuple((t.pauli_type, t.value) for t in g)))
            else:
                for t in inst.targets_copy():
                    recs.append((n, t.value))
    return recs, dict(obs), dets


def xor_set(lst):
    s = set()
    for r in lst:
        s ^= {r}
    return s


def logical_split(kind, d1, cult_mode='all_to_X'):
    """Xbar / Zbar of the final code and their record sets a, b.

    The final MPP's first product group is GSJ's Y_L.  Xbar = its X part, Zbar = its Z part.
    GSJ's record set c (escape + cultivation records) is split as follows:
      escape records (after the last T layer): MX records -> a (Xbar), M records -> b (Zbar)
        (the escape is a CSS Clifford circuit, so X-type flows only use MX records and Z-type flows only M)
      cultivation records (before the last T layer): cult_mode='all_to_X' puts them all into a (spec rule:
        corrections before or at the H_XY checks are Z_L corrections); cult_mode='css' splits them like the
        escape records.
    """
    c = gsj_css(kind, d1)
    recs, obs, dets = measurement_info(c)
    cset = xor_set(obs[0])
    # final Y_L record = first group of the last MPP
    last_mpp = [k for k, r in enumerate(recs) if r[0] == 'MPP']
    nfinal = 0
    for inst in reversed(list(c)):
        if inst.name == 'MPP':
            nfinal = len(inst.target_groups())
            final_groups = inst.target_groups()
            break
    yl = len(recs) - nfinal
    assert yl in cset
    ylp = final_groups[0]
    xq = sorted(t.value for t in ylp if t.pauli_type in 'XY')
    zq = sorted(t.value for t in ylp if t.pauli_type in 'ZY')
    yq = sorted(t.value for t in ylp if t.pauli_type == 'Y')
    # cut = number of measurements before the last T proxy
    m = 0
    cut = None
    for inst in c:
        if inst.name in ('S', 'S_DAG'):
            cut = m
        elif inst.name not in ANNOT and inst.name not in NOISE and stim.gate_data(inst.name).produces_measurements:
            m += len(inst.target_groups())
    a, b = set(), set()
    if cult_mode == 't_world' and d1 == 3:
        cult_mode = 'all_to_X'
    for r in cset - {yl}:
        kind_r = recs[r][0]
        if r < cut and cult_mode == 'all_to_X':
            a.add(r)
        elif kind_r == 'MX':
            a.add(r)
        elif kind_r == 'M':
            if cult_mode == 't_world' and r < cut:
                continue   # replaced by the logical X frame of the classically controlled d = 5 check, below
            b.add(r)
        else:
            raise AssertionError(f'unexpected record kind {kind_r} in observable')
    if cult_mode == 't_world':
        # X frame carried through the d = 5 check: its Zbar flip at the cut is the parity of the orientation flips
        # F_q over the qubits of the cut's Z representative (|Zrep| odd, see d5_check_feedback)
        fb = d5_check_feedback(kind, d1)
        zrep = cut_logical_reps(kind, d1)['Z']
        assert zrep is not None and set(zrep) <= set(fb['data']) and len(zrep) % 2 == 1
        for q in zrep:
            b ^= set(fb['R'][q])
    return dict(xq=xq, zq=zq, yq=yq, a=sorted(a), b=sorted(b), c=sorted(cset - {yl}), yl=yl, cut=cut,
                nmeas=len(recs), nfinal=nfinal, recs=recs, dets=dets, final_groups=final_groups)


CACHE_DIR = __import__('os').environ.get('CULT_CACHE') or __import__('os').path.join(__import__('os').path.dirname(__import__('os').path.abspath(__file__)), '..', 'cache')


def cut_logical_reps(kind, d1):
    """Logical X and Z representatives on the data at the cut (after the last T layer) for which the signed escape
    flows  Xrep -> Xbar_final xor a_esc  and  Zrep -> Zbar_final xor b_esc  hold (a_esc / b_esc = MX / M records of
    GSJ's escape record set).  Found by search over data stabilizers; cached on disk."""
    import itertools
    import json
    import os
    fn = os.path.join(CACHE_DIR, f'reps_{kind}_d{d1}.json')
    if os.path.exists(fn):
        return json.load(open(fn))
    L = logical_split(kind, d1, cult_mode='css')
    c = gsj_css(kind, d1)
    n = c.num_qubits
    insts = list(c)
    k_last = max(k for k, i in enumerate(insts) if i.name in ('S', 'S_DAG'))
    k_mpp = max(k for k, i in enumerate(insts) if i.name == 'MPP')
    data = sorted(t.value for t in insts[k_last].targets_copy())
    esc = stim.Circuit()
    for i in insts[k_last + 1:k_mpp]:
        if i.name not in ('DETECTOR', 'OBSERVABLE_INCLUDE'):
            esc.append(i)
    cut = L['cut']
    a_esc = [r - cut for r in L['a'] if r >= cut]
    b_esc = [r - cut for r in L['b'] if r >= cut]
    sim = stim.TableauSimulator()
    sim.set_num_qubits(n)
    for i in insts[:k_last + 1]:
        if i.name in ANNOT or i.name in ('S', 'S_DAG'):
            continue
        sim.do(i)
    dset = set(data)
    xst, zst = [], []
    for s in sim.canonical_stabilizers():
        sup = [q for q in range(n) if s[q]]
        if sup and set(sup) <= dset:
            ty = {s[q] for q in sup}
            if ty == {1}:
                xst.append(sup)
            elif ty == {3}:
                zst.append(sup)
    px, pz = xbar_zbar_paulistrings(L, n)
    out = {}
    for ty, gens, target, meas, nm in (('X', xst, px, a_esc, 'X'), ('Z', zst, pz, b_esc, 'Z')):
        good = []
        for bits in itertools.product((0, 1), repeat=len(gens)):
            sup = set(data)
            for b, g in zip(bits, gens):
                if b:
                    sup ^= set(g)
            P = stim.PauliString(n)
            for q in sup:
                P[q] = ty
            if esc.has_flow(stim.Flow(input=P, output=target, measurements=meas)):
                good.append(sorted(sup))
        assert len(good) <= 1, (nm, len(good))
        out[nm] = good[0] if good else None
    os.makedirs(CACHE_DIR, exist_ok=True)
    json.dump(out, open(fn, 'w'))
    return out


def xbar_zbar_paulistrings(L, n):
    px = stim.PauliString(n)
    pz = stim.PauliString(n)
    for q in L['xq']:
        px[q] = 'X'
    for q in L['zq']:
        pz[q] = 'Z'
    return px, pz


def frame_circuit_tail(L, nmeas_total, fb_sets=()):
    """Instructions appended to the frame circuit: noiseless MPP Xbar, Zbar and the observables.

    obs 0 = Xbar (a + MPP Xbar), obs 1 = Zbar (b + MPP Zbar), obs 2 = GSJ Y_L (c + final Y_L record),
    obs 3 + j = parity of the feedback record set j of the classically controlled d1 = 5 check (if any).
    """
    t = stim.Circuit()
    xs = []
    for q in L['xq']:
        xs += [stim.target_x(q), stim.target_combiner()]
    zs = []
    for q in L['zq']:
        zs += [stim.target_z(q), stim.target_combiner()]
    t.append('MPP', xs[:-1])
    t.append('MPP', zs[:-1])
    N = nmeas_total + 2
    rel = lambda r: stim.target_rec(r - N)
    t.append('OBSERVABLE_INCLUDE', [rel(r) for r in L['a']] + [rel(nmeas_total)], 0)
    t.append('OBSERVABLE_INCLUDE', [rel(r) for r in L['b']] + [rel(nmeas_total + 1)], 1)
    t.append('OBSERVABLE_INCLUDE', [rel(r) for r in L['c']] + [rel(L['yl'])], 2)
    for j, R in enumerate(fb_sets):
        t.append('OBSERVABLE_INCLUDE', [rel(r) for r in R], 3 + j)
    return t


def strip_observables(circ):
    out = stim.Circuit()
    for inst in circ:
        if inst.name != 'OBSERVABLE_INCLUDE':
            out.append(inst)
    return out


# ----------------------------------------------------------------------------------------------
# classically controlled T orientation for the d1 = 5 check
# ----------------------------------------------------------------------------------------------
def feedback_rule(kind, d1):
    """For d1 = 5: the growth from d = 3 to d = 5 leaves a random logical X frame (random superdense gauge
    outcomes) in front of the d = 5 double check.  With S proxies it is a harmless Pauli frame, with real T gates
    the check would measure (X - Y)/sqrt2 instead of H_XY half of the time.  The T layers of the d = 5 check must
    therefore follow the frame: T <-> T_DAG when the frame bit is 1.  The frame bit is the parity of the record
    set R with flow  1 -> Y^19 (d = 5 data, just before the d = 5 T_DAG layer) xor R  in the S-proxy circuit.

    Returns dict(adaptive_qubits, R, n_adaptive) (empty for d1 = 3)."""
    if d1 == 3:
        return dict(R=[], d5_data=[], n_adaptive=0)
    c = gsj_css(kind, d1)
    insts = list(c)
    ks = [k for k, i in enumerate(insts) if i.name in ('S', 'S_DAG')]
    k5 = ks[-2]   # the d = 5 S_DAG layer (last two proxy layers form the d = 5 check)
    assert insts[k5].name == 'S_DAG' and insts[ks[-1]].name == 'S'
    data = sorted(t.value for t in insts[k5].targets_copy())
    assert sorted(t.value for t in insts[ks[-1]].targets_copy()) == data and len(data) == 19
    prefix = stim.Circuit()
    for i in insts[:k5]:
        if i.name not in ('DETECTOR', 'OBSERVABLE_INCLUDE'):
            prefix.append(i)
    y = stim.PauliString(c.num_qubits)
    for q in data:
        y[q] = 'Y'
    sol = prefix.solve_flow_measurements([stim.Flow(output=y)])[0]
    assert sol is not None
    assert prefix.has_flow(stim.Flow(output=y, measurements=sol))
    return dict(R=sorted(sol), d5_data=data, n_adaptive=2 * len(data))


def d5_orientation_pattern(kind, d1):
    """Fixed T / T_DAG orientation pattern for the d1 = 5 check.

    Transversal T X T^dag = H_XY is a logical operator of the colour code only if every Z stabilizer s on the data
    has sign i^(-|s|).  Right before the d = 5 check GSJ's circuit leaves deterministic signs that violate this
    (they are harmless for S proxies).  Flipping T <-> T_DAG on the support of an X-type vector v with
    |v . s| = [sign(s) != i^(-|s|)] for every Z stabilizer s is equivalent to the Pauli X^v in front of the check
    and makes the check a logical H_XY measurement again.  Returns dict qubit -> 0/1 (and the stabilizer data)."""
    if d1 == 3:
        return {}, []
    c = gsj_css(kind, d1)
    insts = list(c)
    ks = [k for k, i in enumerate(insts) if i.name in ('S', 'S_DAG')]
    k5 = ks[-2]
    data = sorted(t.value for t in insts[k5].targets_copy())
    sim = stim.TableauSimulator()
    sim.set_num_qubits(c.num_qubits)
    for i in insts[:k5]:
        if i.name in ANNOT:
            continue
        sim.do(i)
    dset = set(data)
    rows = []
    for s in sim.canonical_stabilizers():
        sup = [q for q in range(c.num_qubits) if s[q]]
        if sup and set(sup) <= dset and all(s[q] == 3 for q in sup):
            w = len(sup)
            want = 1 if w % 4 == 0 else -1
            rows.append(([data.index(q) for q in sup], int(s.sign.real != want), w, int(s.sign.real)))
    assert len(rows) == (len(data) - 1) // 2, len(rows)
    # solve A v = b over GF(2)
    nq = len(data)
    A = np.zeros((len(rows), nq), dtype=np.uint8)
    bvec = np.zeros(len(rows), dtype=np.uint8)
    for r, (cols, viol, w, sg) in enumerate(rows):
        A[r, cols] = 1
        bvec[r] = viol
    M = np.concatenate([A, bvec[:, None]], axis=1)
    piv = []
    r = 0
    for col in range(nq):
        hit = [i for i in range(r, len(rows)) if M[i, col]]
        if not hit:
            continue
        M[[r, hit[0]]] = M[[hit[0], r]]
        for i in range(len(rows)):
            if i != r and M[i, col]:
                M[i] ^= M[r]
        piv.append(col)
        r += 1
    v = np.zeros(nq, dtype=np.uint8)
    for i, col in enumerate(piv):
        v[col] = M[i, -1]
    assert np.all((A.astype(int) @ v) % 2 == bvec)
    return {q: int(v[i]) for i, q in enumerate(data)}, rows


def _gf2_right_inverse(A):
    """A (r x n) full row rank over GF(2) -> G (n x r) with A G = I."""
    r, n = A.shape
    M = np.concatenate([A.copy() % 2, np.eye(r, dtype=np.uint8)], axis=1).astype(np.uint8)
    piv = []
    row = 0
    for col in range(n):
        hit = [i for i in range(row, r) if M[i, col]]
        if not hit:
            continue
        M[[row, hit[0]]] = M[[hit[0], row]]
        for i in range(r):
            if i != row and M[i, col]:
                M[i] ^= M[row]
        piv.append(col)
        row += 1
        if row == r:
            break
    assert row == r, 'A is not full row rank'
    # M[:, :n] = E A in reduced form with pivots piv; M[:, n:] = E.  A G = I  <=>  (E A) G = E.
    G = np.zeros((n, r), dtype=np.uint8)
    for i, col in enumerate(piv):
        G[col, :] = M[i, n:]
    assert np.array_equal((A.astype(int) @ G.astype(int)) % 2, np.eye(r, dtype=int))
    return G


@functools.lru_cache(maxsize=None)
def d5_check_feedback(kind, d1):
    """Classically controlled T orientation for every qubit of the d1 = 5 check.

    In front of the d = 5 check the data carry a Pauli X frame relative to a reference code state on which the
    transversal check measures the logical H_XY: (i) the Z stabilizers s must have sign i^(-|s|) (GSJ's circuit
    leaves record-dependent signs that violate this, harmless for S proxies), (ii) the logical Y^19 must have the
    reference sign.  Both are parities of measurement records (stim flows 1 -> Z_s xor R_s and 1 -> Y^19 xor R_Y
    in the S-proxy prefix).  We pick the X frame X^v(m) that fixes (i) through a fixed GF(2) right inverse of the
    stabilizer support matrix, add X^19 when (ii) is still violated, and flip T <-> T_DAG on every qubit of the
    frame, in both layers of the check.  The constant of (ii) is left as c0 (the caller picks the c0 for which the
    ideal circuit is deterministic).

    Returns dict(data=[19 qubits], R={q: sorted record list}, c={q: constant without c0}, rows=...)."""
    if d1 == 3:
        return dict(data=[], R={}, c={}, rows=[])
    c = gsj_css(kind, d1)
    insts = list(c)
    ks = [k for k, i in enumerate(insts) if i.name in ('S', 'S_DAG')]
    k5 = ks[-2]
    assert insts[k5].name == 'S_DAG' and insts[ks[-1]].name == 'S'
    data = sorted(t.value for t in insts[k5].targets_copy())
    n = c.num_qubits
    prefix = stim.Circuit()
    for i in insts[:k5]:
        if i.name not in ('DETECTOR', 'OBSERVABLE_INCLUDE'):
            prefix.append(i)
    sim = stim.TableauSimulator()
    sim.set_num_qubits(n)
    sim.do(prefix)
    dset = set(data)
    supports = []
    for s in sim.canonical_stabilizers():
        sup = [q for q in range(n) if s[q]]
        if sup and set(sup) <= dset and all(s[q] == 3 for q in sup):
            supports.append(sup)
    assert len(supports) == (len(data) - 1) // 2
    flows = []
    Rs, ks_ = [], []
    for sup in supports:
        P = stim.PauliString(n)
        for q in sup:
            P[q] = 'Z'
        R = prefix.solve_flow_measurements([stim.Flow(output=P)])[0]
        assert R is not None
        plus = prefix.has_flow(stim.Flow(output=P, measurements=R))
        minus = prefix.has_flow(stim.Flow(output=-P, measurements=R))
        assert plus != minus
        sign = 1 if plus else -1
        want = 1 if len(sup) % 4 == 0 else -1
        Rs.append(set(R))
        ks_.append(int(sign != want))
    Y = stim.PauliString(n)
    for q in data:
        Y[q] = 'Y'
    RY = prefix.solve_flow_measurements([stim.Flow(output=Y)])[0]
    assert RY is not None
    kY = 0 if prefix.has_flow(stim.Flow(output=Y, measurements=RY)) else 1
    A = np.zeros((len(supports), len(data)), dtype=np.uint8)
    for i, sup in enumerate(supports):
        A[i, [data.index(q) for q in sup]] = 1
    G = _gf2_right_inverse(A)
    Rq, cq = {}, {}
    for j, q in enumerate(data):
        R = set()
        cc = 0
        for i in range(len(supports)):
            if G[j, i]:
                R ^= Rs[i]
                cc ^= ks_[i]
        Rq[q], cq[q] = R, cc
    # |v| parity and the logical part
    Rv = set()
    cv = 0
    for q in data:
        Rv ^= Rq[q]
        cv ^= cq[q]
    RL = set(RY) ^ Rv
    cL = kY ^ cv
    R_tot = {q: sorted(Rq[q] ^ RL) for q in data}
    c_tot = {q: cq[q] ^ cL for q in data}
    return dict(data=data, R=R_tot, c=c_tot, supports=supports, stab_records=[sorted(r) for r in Rs],
                stab_violation_const=ks_, RY=sorted(RY))
