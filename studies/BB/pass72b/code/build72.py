"""studies/BB/pass72b copy of studies/BB/pass72/code/build72.py, the native [[72,12,6]] pass with a qutrit surface catalyst.

Changes against pass72's build72.py (everything else is verbatim):
  * set 5 = pass72b: outer bb72:0, catalyst qsurf:5:3, d_eff = 4;
  * knob 'groups': an explicit control partition for seq:m control (checked: a partition of the catalyst
    positions, no group holding a logical support);
  * knob 'colz' (pass72b schedule): every layer is bracketed by Z-only rounds of the three outer Z checks that hold
    its column qubit. The round before the layer puts the column's last Z-check CNOT (slot 5 of the depth-7 Z-only
    layout) in the tick just before the fan-out, the round after it puts the column's first Z-check CNOT (slot 3) in
    the first tick after the unfan. A round is moved later (post) or the layer is moved later (pre) until the round
    clashes with no op already placed, its ancillas are free and it overlaps no full outer round. 'colz_slack' k
    skips the round before a layer when the column's last Z-check CNOT is at most k ticks before the fan-out already
    (the preparation or the round between the gates). 'colz_align' (SI1000) moves each round's ancilla reset and
    measurement into ticks that already hold a reset or a measurement, so the global resonator rule adds no tick.
    Every round is recorded in meta['colz'] with its window lengths;
  * the round between the gates and the final rounds start after the last colz measurement.

pass72's notes follow.

Changes against protocols/build.py (everything else is verbatim):
  * the outer gadgets come from code/outer72.py (protosim gadgets/outer.py plus bb72_code and the depth-7 round
    layout of Bravyi et al.), imported as O;
  * outer spec 'bb72:<j>' = logical j of the symplectic basis of studies/BB/baseline/logicals_72.json; col_perm works
    for it as for bb42;
  * with the depth-7 layout a full round leaves the data free only from its returned tick (its last CNOT slot shares
    the Z-measurement tick), so the column-free ticks after the preparation and after tight full rounds use t, not
    t - 1 (a Z-only round frees the data at t - 1 as before);
  * set 4 = the native pass: outer bb72:0, catalyst qr19_steane, d_eff = 6.

Original docstring follows.

protosim protocols (agent G1): one catalysed pass that makes one logical |omega^2>_L.

    from protocols.build import build_protocol
    c, meta = build_protocol(3, 'baseline', 'SD6', 1e-3, path='protocols/out/set3_baseline_SD6_1e-3.pir')

build_protocol(set_id, variant, noise, p, path=None) returns (core.ir.Circuit, metadata dict).  ``variant`` is
'baseline' (spec Sec. 7.1) or a dict of the knobs of spec Sec. 7.2 (see KNOBS below and protocols/README.md).
The circuit is written (noise pass and SI1000 compilation by core/ir.py) when ``path`` is given; the metadata
(knobs, resources, detector stages, timeline, real-time decoders, outer and catalyst info) is stored in
``c.meta['protocol']`` (hence in <stem>.meta.json) and also returned.

CLI:  python3 protocols/build.py --set 3 --variant baseline --noise SD6 --p 1e-3 [--out protocols/out]
      python3 protocols/build.py --set 3 --variant '{"blocks": "jit", "catalyst": "qsurf:5:3"}' ...
      python3 protocols/build.py --preset set3_r1 ...   (named redesigns, PRESETS below)
"""
import argparse
import copy
import json
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.normpath(os.path.join(HERE, '..'))
if ROOT not in sys.path:
    sys.path.insert(0, ROOT)

from core.ir import Circuit, NoiseModel  # noqa: E402
sys.path.insert(0, HERE)
import outer72 as O  # noqa: E402
from gadgets import blocks as B  # noqa: E402
from gadgets.catalyst import Catalyst  # noqa: E402

TABLES = os.path.join(HERE, 'tables')

SETS = {
    1: dict(outer='shor49', catalyst='colour7_steane', deff=3),
    2: dict(outer='bb42', catalyst='qr19_steane', deff=6),
    3: dict(outer='surface:5x5', catalyst='golay_steane', deff=5),
    4: dict(outer='bb72:0', catalyst='qr19_steane', deff=6),
    5: dict(outer='bb72:0', catalyst='qsurf:5:3', deff=4),
}

KNOBS = dict(
    control='spatial',      # 'spatial' | 'seq:m'
    blocks='upfront',       # 'upfront' | 'jit'
    strip='mx',             # 'mx' | 'unfan' | 'unfan:defer'
    outer_ec='none',        # 'none' | 'zmid:k' | 'zevery:L' | 'nonstraddle' (comma list allowed, e.g. 'zmid:1,zevery:2')
    catalyst=None,          # 'golay_steane' | 'qr19_steane' | 'colour7_steane' | 'qsurf:dX:dZ' (None: the set's)
    cat_mode='correct',     # G2 catalyst mode: 'correct' (lookup + correction tick per round) | 'detect' (PS only)
    outer=None,             # 'shor49' | 'bb42' | 'bb42m[:i]' | 'surface:RxC' (None: the set's)
    prep_rounds=None,       # outer Z-check rounds of the preparation (None: d_eff)
    post_rounds=None,       # expanded Z rounds after an upfront fan-out (None: d_eff for upfront, 0 for jit)
    final_rounds=None,      # rounds of all outer checks after the strip (None: d_eff)
    cat_prep_cycles=2,      # qsurf catalyst: syndrome cycles in the preparation
    last_ec=True,           # catalyst round after the last layer of gate 2
    seed=0,                 # seq:m group proposal seed
    outer_col=None,         # surface outer code: column of Zbar / branch bits (None: most Z checks; 0: boundary column)
    outer_ps=True,          # False: outer-code detectors carry no 'PS' tag (engine abort=1 then stops only on catalyst
                            # and flag detectors; the outer code is decoded in post-processing)
    prep_full=False,        # True: the outer preparation rounds measure X checks too (Z errors caught from the start)
    cat_ps='all',           # 'all': every catalyst detector is post-selected (engine abort); 'prep': only the
                            # catalyst preparation (PASS/FINAL catalyst detectors are recorded for soft policies)
    flag_ps=True,           # False: copy-flag detectors are recorded but not post-selected
    cat_abs=False,          # qsurf catalyst: absolute (raw) cycle detectors instead of cycle differences
    # main session, sparse catalyst checking (detect mode): a catalyst cycle after every cat_every-th layer (layers
    # counted across both gates); the cycle after the last layer follows last_ec; cat_end adds a confirmation cycle
    # before the final check ('z': Z checks only, 'full': all checks)
    cat_every=1,
    cat_end='none',
    npool=None,             # strip='unfan:reuse': number of copy pools (copies reset once at tick 0, never measured)
    cat_anc_sets=1,         # qsurf catalyst in detect mode: 2 alternating ancilla sets (one measurement/reset tick per cycle)
    steane_merge=False,     # Steane catalyst: couple both ancilla blocks, then measure them in one tick (3-tick round)
    cat_prep_soft=False,    # catalyst preparation detectors join the TL2 series (first slot) instead of strict PS
    cat_double=False,       # two back-to-back catalyst cycles at every scheduled check point (a single deviation is then
                            # a measurement error or an error between the two cycles, never an error that lived through
                            # layers on both sides of the check point)
    pipe=False,             # pipelined layers inside a check window: the next layer starts one tick after the previous
    witness=False,          # main session (strip='unfan:reuse', seq:3): a witness qubit per column, fanned out from the
                            # column at its gate-1 layer (it controls one group there), unfanned right after the
                            # column's gate-2 layer and measured with all witnesses in one tick at the end (PS flag).
                            # It fires iff the column value changed between the two layers, so a control flip of
                            # only one gate needs a third fault (on the witness) to stay hidden.
    zlocal=False,           # main session: the zevery rounds measure only the Z checks that contain a column qubit (they
                            # exist to bracket the layers; the other checks only add CZ noise on the data)
    tight=False,            # main session: tight bracketing of the layer groups by the zevery rounds: the round's ancilla
                            # resets move into the group's layer ticks (the column qubits are busy then, so no resonator
                            # idle on them), the columns are free from the round's measurement tick, and the next
                            # group's fan-out starts as early as possible (col and copies then wait entangled, where an
                            # X error is a partial flip that the catalyst detects)
    col_perm=None,          # set 2 (bb outer codes): order of the column qubits (layer order within a gate), a
                            # permutation of range(w) applied to the code's column list
    zevery_full=False,      # set 2: the zevery rounds also measure the X checks that do not straddle the set of columns
                            # whose layer of the current gate is done (they commute with the partially applied gate)
    zskip_end=False,        # set 2: no zevery round after the last layer of gate 1 (the fmid/zmid round follows at once)
    early_fo=False,         # set 2 (tight, unfan:reuse): fan-outs start as soon as the column and its pool are free, also
                            # before the catalyst preparation ends (from the measurement tick of the preceding round)
    copy_flags=False,       # main session (strip='unfan:reuse'): measure every pool copy once, in the first tick after
                            # its last unfan, with a post-selected detector (tag CPF).  A copy that holds an X error
                            # when it is fanned out or unfanned stays flipped for all its later layers (a stuck copy:
                            # the wrong control on its group, which the catalyst only partly detects); the flag
                            # rejects it.  Kept separate from FLAG so that flag_ps=False does not soften it.
    npool_unfan=None,       # SD6 redesign (c22): strip='unfan' (fresh, flagged copies per layer) with this many pools
    alap_resets=False,      # SD6 redesign (c22): move every ancilla reset to the tick before its first gate (core/alap.py),
                            # so no live qudit waits at the full SD6 idle rate between its reset and its first gate
    keep_copy=False,        # main session (strip='unfan:reuse', seq:3): copy 1 of column r is fanned out at its gate-1
                            # layer and kept until its gate-2 layer, where it controls the same catalyst group again.
                            # A change of the column value between the gates then makes the gate-2 controls disagree
                            # (a partial flip the catalyst detects) instead of a single-gate flip only lambda sees.
    groups=None,            # pass72b: explicit control partition for seq:m (list of m lists of catalyst positions)
    colz=False,             # pass72b: Z-only rounds of the column's three Z checks right before and after each layer
    colz_slack=0,           # pass72b: skip the round before a layer if the column's last Z-check CNOT is this close
    colz_align=False,       # pass72b (SI1000): colz resets and measurements only in ticks that already reset or measure
    colz_search=40,         # pass72b: how many ticks a colz round or a layer may move to find a free slot
    colz_align_wait=8,      # pass72b (colz_align): how many ticks a colz measurement may wait for a measuring tick
    colz_fmid_post=True,    # pass72b: the full round between the gates may be the round after the last layers of gate 1
    colz_fmid_cols=2,       # pass72b: how many of the last gate-1 columns may use it (each window <= colz_slack)
    cat_meas_cc=False,      # pass72b: a layer's CC may start in the measurement tick of the catalyst cycle before it
    shift_meas=False,       # pass72b, as R8S: the shift goes into the measurement tick of the cycle before it
    copy_reset=None,        # pass72b (strip unfan:reuse): 'late' resets each pool right before its first fan-out
    cat_pattern=None,       # pass72b: positions r (0-based, both gates) after whose layer a catalyst cycle runs
    cpf_nowait=False,       # pass72b (copy_flags): the catalyst final check does not wait for the copy flags
    colz_post_defer=False,  # pass72b: a layer's colz round after it is placed after the next layer's catalyst cycle
    colz_rm_align=False,    # pass72b (SI1000): after placement, colz resets and measurements move into ticks that
                            # already reset or measure (global resonator rule), see colz_rm_align()
    colz_rm_wait=10,        # pass72b: how many ticks a colz measurement may wait for such a tick
)

PRESETS = {
    # set 3 redesigns, strict post-selection oriented (catalyst in detect mode)
    'set3_jit_golay': dict(blocks='jit', catalyst='golay_steane', cat_mode='detect', strip='mx'),
    'set3_jit_qsurf53': dict(blocks='jit', catalyst='qsurf:5:3', cat_mode='detect', strip='mx'),
    'set3_jit_qsurf53_unfan': dict(blocks='jit', catalyst='qsurf:5:3', cat_mode='detect', strip='unfan'),
    'set3_jit_qsurf53_ns': dict(blocks='jit', catalyst='qsurf:5:3', cat_mode='detect', strip='unfan',
                                outer_ec='nonstraddle'),
    'set3_seq3_qsurf53': dict(blocks='jit', control='seq:3', catalyst='qsurf:5:3', cat_mode='detect',
                              strip='unfan'),
    'set3_upfront_qsurf53': dict(blocks='upfront', catalyst='qsurf:5:3', cat_mode='detect'),
    # lean strict-mode design: one preparation round, no noisy outer rounds after the strip (the ideal final round
    # detects what is left), one catalyst preparation cycle, unfan flags
    # zmid:1 (one Z round between the gates) catches a column X error before gate 1 that a second X after gate 2
    # would otherwise undo: without it two faults give an undetected X-bar (strat k=2, protocols/README.md)
    'set3_strict_lean': dict(blocks='jit', catalyst='qsurf:5:3', cat_mode='detect', strip='unfan', prep_rounds=1,
                             final_rounds=0, cat_prep_cycles=1, outer_ec='zmid:1'),
    'set3_strict_lean53': dict(outer='surface:5x3', blocks='jit', catalyst='qsurf:5:3', cat_mode='detect',
                               strip='unfan', prep_rounds=1, final_rounds=0, cat_prep_cycles=1, outer_ec='zmid:1'),
    'set3_strict_lean53_nomid': dict(outer='surface:5x3', blocks='jit', catalyst='qsurf:5:3', cat_mode='detect',
                                     strip='unfan', prep_rounds=1, final_rounds=0, cat_prep_cycles=1),
    # set 2 redesigns (BB [[42,6,6]], seven blocks)
    'set2_jit_qr19': dict(blocks='jit', catalyst='qr19_steane', cat_mode='detect', strip='mx'),
    'set2_jit_qsurf73': dict(blocks='jit', catalyst='qsurf:7:3', cat_mode='detect', strip='unfan'),
    'set2_jit_qsurf73_ns': dict(blocks='jit', catalyst='qsurf:7:3', cat_mode='detect', strip='unfan',
                                outer_ec='nonstraddle'),
}


def parse_variant(set_id, variant):
    k = dict(KNOBS)
    if variant in (None, 'baseline'):
        pass
    elif isinstance(variant, str) and variant in PRESETS:
        k.update(PRESETS[variant])
    elif isinstance(variant, str):
        k.update(json.loads(variant))
    else:
        k.update(dict(variant))
    s = SETS[set_id]
    if k['catalyst'] is None:
        k['catalyst'] = s['catalyst']
    if k['outer'] is None:
        k['outer'] = s['outer']
    deff = s['deff']
    if k['prep_rounds'] is None:
        k['prep_rounds'] = deff
    if k['final_rounds'] is None:
        k['final_rounds'] = deff
    if k['post_rounds'] is None:
        k['post_rounds'] = deff if k['blocks'] == 'upfront' else 0
    unknown = set(k) - set(KNOBS)
    if unknown:
        raise ValueError('unknown knobs %s' % sorted(unknown))
    return k


def permute_column(code, perm):
    """reorder the column (branch bits, layer order) of an outer code and recompute the derived lists."""
    perm = [int(x) for x in perm]
    col = list(code['column'])
    assert sorted(perm) == list(range(len(col))), perm
    column = [col[i] for i in perm]
    HX = np.array(code['HX'], dtype=np.uint8)
    HZ = np.array(code['HZ'], dtype=np.uint8)
    code = dict(code)
    code['column'] = column
    bit_of = [-1] * code['n']
    for r, q in enumerate(column):
        bit_of[q] = r
    code['bit_of'] = bit_of
    code['xmask'] = [[int(HX[a, q]) for q in column] for a in range(HX.shape[0])]
    code['zcol'] = [[r for r, q in enumerate(column) if HZ[a, q]] for a in range(HZ.shape[0])]
    return code


def outer_code(spec, col=None, perm=None):
    if spec.startswith('bb72'):
        j = int(spec.split(':')[1]) if ':' in spec else 0
        return O.bb72_code(col=j, perm=perm)
    if perm is not None and not (spec.startswith('bb42')):
        raise ValueError('col_perm is implemented for bb outer codes only')
    if spec.startswith('bb42') and perm is not None:
        return permute_column(outer_code(spec), perm)
    if spec == 'shor49':
        return O.shor_code(7)
    if spec == 'bb42':
        return O.bb42_code()
    if spec.startswith('bb42m'):
        # set-2 surface-catalyst variant: logical i of the mixed basis ('bb42m' = 'bb42m:0', Zbar of weight 6)
        i = int(spec.split(':')[1]) if ':' in spec else 0
        return O.bb42_code(row=i, basis='mixed')
    if spec.startswith('surface:'):
        R, C = (int(v) for v in spec.split(':')[1].split('x'))
        return O.surface_code(R, C, col=col)
    raise ValueError('unknown outer code %r' % spec)


def parse_outer_ec(s):
    out = {}
    for part in [x for x in str(s).split(',') if x and x != 'none']:
        if part.startswith('zmid:'):
            out['zmid'] = int(part.split(':')[1])
        elif part.startswith('fmid:'):
            # main session: full rounds (X and Z checks) between the gates; the X checks commute with the joint state
            # because every X check meets the Zbar column in an even number of qubits (needs disentangled copies)
            out['zmid'] = int(part.split(':')[1])
            out['fmid'] = True
        elif part.startswith('zevery:'):
            out['zevery'] = int(part.split(':')[1])
        elif part == 'nonstraddle':
            out['nonstraddle'] = True
        else:
            raise ValueError('unknown outer_ec %r' % part)
    return out


class _Builder:
    def __init__(self, set_id, variant, noise, p):
        self.set_id = set_id
        self.k = parse_variant(set_id, variant)
        self.variant_name = variant if isinstance(variant, str) else 'custom'
        self.noise, self.p = noise, p
        self.deff = SETS[set_id]['deff']
        self.oec = parse_outer_ec(self.k['outer_ec'])
        if self.oec.get('nonstraddle') and self.k['blocks'] != 'jit':
            raise ValueError('outer_ec=nonstraddle needs blocks=jit (the X checks of upfront blocks are lifted to '
                             'weight 2 n2 + 2)')
        self.phases = []
        self.rt = []

    # ------------------------------------------------------------------ helpers
    def ph(self, name, t0, t1, **kw):
        self.phases.append(dict(name=name, t0=int(t0), t1=int(t1), **kw))

    def tags(self, sector, stage):
        if not self.k.get('outer_ps', True):
            return ('OUT', sector, stage)
        return ('PS', sector, stage)

    def zround_outer(self, t0, stage, which='Z', subset=None, noiseless=False, reset_tick=None):
        """bare outer Z checks (Z-only schedule) with difference detectors."""
        oc = self.oc
        zc = O.zchecks_of(oc, which=which, subset=subset)
        K = oc['sched']['nz'] if which == 'Z' else oc['sched']['nfull']
        zr, _, t = O.emit_round(self.c, t0, zchecks=zc, nslots=K, noiseless=noiseless, reset_tick=reset_tick)
        idx = list(range(len(oc['HZ']))) if subset is None else list(subset)
        for a, r in zip(idx, zr):
            self.tr.update(('Z', a), r, self.tags('ZS', stage), mode='diff')
        return zr, t

    def full_round(self, t0, stage, xsubset=None, noiseless=False, reset_tick=None):
        oc = self.oc
        zc = O.zchecks_of(oc, which='full')
        xidx = list(range(len(oc['HX']))) if xsubset is None else list(xsubset)
        xc = O.xchecks_of(oc, subset=xidx)
        zr, xr, t = O.emit_round(self.c, t0, zchecks=zc, xchecks=xc, nslots=oc['sched']['nfull'],
                                 noiseless=noiseless, reset_tick=reset_tick)
        self._note_full(t0)
        for a, r in enumerate(zr):
            self.tr.update(('Z', a), r, self.tags('ZS', stage), mode='diff')
        for a, r in zip(xidx, xr):
            self.tr.update(('X', a), r, self.tags('XS', stage), mode='diff_or_abs')
        return t

    def expanded_round(self, t0, stage, blocks):
        orec, irec, t = B.expanded_zround(self.c, t0, self.oc, blocks)
        for a, r in enumerate(orec):
            self.tr.update(('Z', a), r, self.tags('ZS', stage), mode='diff')
        for bi, b in enumerate(blocks):
            for kk, r in enumerate(irec[bi]):
                key = ('I', b['r'], kk)
                self.tr.update(key, r, self.tags('ZS', stage), mode='diff_or_abs')
        return t

    def lut2_table(self, blocks):
        sizes = '-'.join(str(b['n']) for b in blocks)
        path = os.path.join(TABLES, '%s_blocks%s.lut2.json' % (self.oc['name'], sizes))
        if not os.path.exists(path):
            B.outer_lut2(self.oc, blocks, path=path)
        return path

    # ------------------------------------------------------------------ main
    def build(self):
        k = self.k
        c = self.c = Circuit()
        code = outer_code(k['outer'], k.get('outer_col'), k.get('col_perm'))
        self.family = code['family']
        # depth-7 round layout for the bb72 outer code (outer72.emit_round)
        self.d7 = (code.get('sched') or {}).get('kind') == 'd7'
        O.D7 = self.d7
        O.reset_state()
        oc = self.oc = O.alloc(c, code, prefix='o')
        self.w = w = len(oc['column'])
        data = oc['data_ids']
        self.tr = O.DetTracker(c)
        # catalyst
        cat = self.cat = Catalyst(c, k['catalyst'], k['cat_mode'], self.noise, cat_prep_cycles=k['cat_prep_cycles'],
                                  abs_dets=k.get('cat_abs', False), anc_sets=k.get('cat_anc_sets', 1),
                                  steane_merge=k.get('steane_merge', False))
        n2 = self.n2 = cat.n
        if self.family == 'shor':
            assert n2 == code['geometry']['m'], 'set 1 needs a catalyst with n2 = 7'
            if k['blocks'] != 'upfront' or k['control'] != 'spatial':
                raise ValueError('set 1 (Shor) supports the baseline only')
        c.set_branches(w)
        for r, q in enumerate(oc['column']):
            c.branch_qubit(r, data[q])
        xbar = [data[q] for q in np.flatnonzero(oc['xL'])]
        zbar = [data[q] for q in np.flatnonzero(oc['zL'])]
        outer_json = {kk: oc[kk] for kk in ('name', 'family', 'n', 'k', 'd', 'dX', 'dZ', 'HX', 'HZ', 'xL', 'zL',
                                            'column', 'bit_of', 'xmask', 'zcol', 'zkind', 'geometry')}
        outer_json.update(data_ids=data, xbar=xbar, zbar=zbar, zanc_ids=oc['zanc_ids'], xanc_ids=oc['xanc_ids'])
        c.set_outer(outer_json)
        # control layout
        ctrl = k['control']
        if ctrl == 'spatial':
            self.nctrl = n2
            self.groups = None
        elif ctrl.startswith('seq:'):
            m = int(ctrl.split(':')[1])
            self.nctrl = m
            if k.get('groups') is not None:
                # pass72b: explicit partition, checked with the builder's own rule
                from codetools import contains_logical_support
                self.groups = [[int(x) for x in g] for g in k['groups']]
                assert len(self.groups) == m, (len(self.groups), m)
                assert not any(contains_logical_support(cat.code, g) for g in self.groups), self.groups
            else:
                self.groups = [list(g) for g in cat.groups(m, seed=k['seed'])]
            assert sorted(x for g in self.groups for x in g) == list(range(n2))
        else:
            raise ValueError('unknown control %r' % ctrl)
        self.t_ref = {}
        t = self.outer_prep()
        if self.family == 'shor':
            self.blocks = [dict(r=r, qubits=[data[q] for q in code['geometry']['blocks'][r]], anc=None, n=7)
                           for r in range(w)]
            t_gate = t
        elif k['blocks'] == 'upfront':
            t_gate = self.expand_upfront(t)
        else:
            self.setup_jit()
            D = B.fanout_depth(self.nctrl)
            # last prep CX on data is at t-2 (standard layout) or t-1 (depth-7 full rounds)
            t_pf = t if (self.d7 and k.get('prep_full')) else t - 1
            self.col_free = {r: t_pf for r in range(w)}
            t_gate = max(t, t_pf + D)
            if k.get('colz'):
                # pass72b: the first layer fans out after its own colz round (or right away if the last preparation
                # round is within colz_slack), so the catalyst preparation is aligned to that layer's CC tick
                self._colz_init()
                F0 = t_pf
                if F0 - 1 - self.last_qz.get(0, -100) > int(k.get('colz_slack', 0)):
                    F0 = max(F0, t + max(self.colz_slots[0]) + 1)
                t_gate = max(t_gate, F0 + D)
            self.window_start = t
            self.t_fanout = {}
        # catalyst preparation, aligned to end when the first layer may start
        dprep = self.cat_prep_duration()
        t_cp = max(0, t_gate - dprep)
        t_cat = cat.prepare(t_cp)
        self.ph('catalyst_prep', t_cp, t_cat, kind=k['catalyst'])
        t_ready = max(t_cat, t_gate)
        # the two gates
        t_ready, t_last_cc = self.gates(t_ready)
        # catalyst final check first. No outer X check may be open on a column qubit at QLINK_FINAL (validator
        # entry FINALX), so the outer rounds after the strip start only once the final check is done.
        t_fc = cat.final_check(t_ready)
        self.ph('final_check', t_ready, t_fc)
        # strip upfront blocks and outer EC
        t_q = self.finish_qubits(t_last_cc, t_fc)
        # ideal final round (noiseless), after the last colz measurement (pass72b)
        t_id = max(t_q, t_fc, self.colz_done_tick(), getattr(self, '_cpf_last', 0))
        t_end = self.full_round(t_id, 'FINAL', noiseless=True)
        for tt in range(t_id, t_end):
            c.noiseless_tick(tt)
        self.ph('ideal_final_round', t_id, t_end)
        # deferred flags (unfan:defer) are measured in the last noisy tick before the ideal round
        if getattr(self, 'deferred_flags', None):
            tf = t_id - 1
            recs = list(c.op(tf, 'M', self.deferred_flags))
            for r in recs:
                c.detector([(1, r)], kind='Q', tags=('PS', 'ZS', 'FLAG', 'PASS'))
        self.t_end = t_end
        # soft-policy tagging: drop 'PS' from catalyst PASS/FINAL detectors and/or from flags
        if k.get('cat_ps', 'all') != 'all' or not k.get('flag_ps', True) or k.get('cat_prep_soft'):
            for d in c._dets:
                tg = d['tags']
                drop = False
                if k.get('cat_ps', 'all') == 'prep' and 'CAT' in tg and ('PASS' in tg or 'FINAL' in tg):
                    drop = True
                # cat_prep_soft (main session 2026-10-06, Steane catalysts): the absolute syndrome detectors of the
                # preparation round become the first slot of each check's TL2 series instead of strict detectors
                if k.get('cat_prep_soft') and 'CAT' in tg and 'CPREP' in tg:
                    drop = True
                if not k.get('flag_ps', True) and 'FLAG' in tg:
                    drop = True
                if drop and 'PS' in tg:
                    d['tags'] = tuple(x for x in tg if x != 'PS') + ('SOFT',)
        if k.get('colz_rm_align'):
            self.colz_rm_align()
        self.finish_meta()
        return c

    def cat_prep_duration(self):
        cc = Circuit()
        cat2 = Catalyst(cc, self.k['catalyst'], self.k['cat_mode'], self.noise,
                        cat_prep_cycles=self.k['cat_prep_cycles'], set_catalyst=False,
                        anc_sets=self.k.get('cat_anc_sets', 1), steane_merge=self.k.get('steane_merge', False))
        return cat2.prepare(0)

    # ------------------------------------------------------------------ phases
    def outer_prep(self):
        c, oc, k = self.c, self.oc, self.k
        data = oc['data_ids']
        if self.family == 'shor':
            m = 7
            blocks = [dict(r=r, qubits=[data[m * r + i] for i in range(m)], anc=None, n=m) for r in range(m)]
            c.op(0, 'RX', [b['qubits'][0] for b in blocks])
            c.op(0, 'R', [q for b in blocks for q in b['qubits'][1:]])
            t = B.emit_fanout(c, None, 1, blocks)
            self.ph('outer_prep_fanout', 0, t)
            recs = [[] for _ in oc['HZ']]
            tr0 = t - 1
            for rnd in range(k['prep_rounds']):
                zc = O.zchecks_of(oc, which='Z')
                zr, _, tr0 = O.emit_round(c, tr0, zchecks=zc, nslots=oc['sched']['nz'])
                for a, r in enumerate(zr):
                    self.tr.update(('Z', a), r, self.tags('ZS', 'OPREP'), mode='abs' if rnd == 0 else 'diff')
                    recs[a].append(r)
            # REPMAJ (mode maj) per block, correction tick
            tc = tr0
            blks = []
            for r in range(m):
                checks = [recs[r * (m - 1) + i] for i in range(m - 1)]
                blks.append(dict(qubits=blocks[r]['qubits'], checks=checks))
            did = c.rtdec(tc, 'REPMAJ', mode='maj', blocks=blks)
            c.op(tc, 'I', list(data))
            self.rt.append(dict(id=did, kind='REPMAJ', mode='maj', tick=tc, targets=list(data)))
            self.ph('outer_prep_rounds', t - 1, tc + 1, rounds=k['prep_rounds'])
            self.prep_recs = recs
            self.window_start = tc
            for r in range(m):
                self.t_ref[r] = tc
            return tc + 1
        recs = [[] for _ in oc['HZ']]
        t = 0
        if k.get('prep_full'):
            zc = O.zchecks_of(oc, which='full')
            xidx = list(range(len(oc['HX'])))
            xc = O.xchecks_of(oc, subset=xidx)
            for rnd in range(k['prep_rounds']):
                t_r0 = t
                zr, xr, t = O.emit_round(c, t, zchecks=zc, xchecks=xc, nslots=oc['sched']['nfull'],
                                         data_reset=('RX', data) if rnd == 0 else None)
                self._note_full(t_r0)
                for a, r in enumerate(zr):
                    self.tr.update(('Z', a), r, self.tags('ZS', 'OPREP'), mode='diff')
                    recs[a].append(r)
                for a, r in zip(xidx, xr):
                    self.tr.update(('X', a), r, self.tags('XS', 'OPREP'), mode='diff_or_abs')
            self.prep_recs = recs
            self.ph('outer_prep', 0, t, rounds=k['prep_rounds'], full=True)
            return t
        zc = O.zchecks_of(oc, which='Z')
        for rnd in range(k['prep_rounds']):
            zr, _, t = O.emit_round(c, t, zchecks=zc, nslots=oc['sched']['nz'],
                                    data_reset=('RX', data) if rnd == 0 else None)
            for a, r in enumerate(zr):
                self.tr.update(('Z', a), r, self.tags('ZS', 'OPREP'), mode='diff')
                recs[a].append(r)
        self.prep_recs = recs
        self.ph('outer_prep', 0, t, rounds=k['prep_rounds'])
        return t

    def expand_upfront(self, t):
        c, oc, k = self.c, self.oc, self.k
        data = oc['data_ids']
        inner = k['post_rounds'] > 0 or bool(self.oec.get('zevery')) or bool(self.oec.get('zmid'))
        blocks = [B.alloc_block(c, r, data[q], self.nctrl, prefix='b', inner=inner)
                  for r, q in enumerate(oc['column'])]
        self.blocks = blocks
        D = B.fanout_depth(self.nctrl)
        # copies reset in the last measurement tick of the preparation, fan-out CX from t
        t_fo = B.emit_fanout(c, t - 1, t, blocks)
        self.t_fanout = {r: t for r in range(self.w)}
        self.ph('fanout', t - 1, t_fo, depth=D)
        if k['post_rounds'] > 0:
            t0 = t_fo - 1 if D > 0 else t_fo
            table = self.lut2_table(blocks)
            tn = B.post_fanout_correction(c, t0, oc, blocks, k['post_rounds'], self.prep_recs, self.tr,
                                          tags=self.tags('ZS', 'PASS'), table=table)
            # detectors of the expanded rounds were made with the tracker: inner keys ('I', r, k)
            self.rt.append(dict(kind='REPMAJ+LUT2', mode='ref', tick=tn - 1, table=table,
                                targets=B.lut2_targets(oc, blocks)))
            self.ph('post_fanout_correction', t0, tn, rounds=k['post_rounds'])
            self.window_start = tn - 1
            for r in range(self.w):
                self.t_ref[r] = tn - 1
            return tn
        self.window_start = t
        for r in range(self.w):
            self.t_ref[r] = t
        return t_fo

    # ---------------------------------------------------------------- JIT blocks
    def setup_jit(self):
        c, oc, k = self.c, self.oc, self.k
        n = self.nctrl
        strip = k['strip']
        self.defer = strip == 'unfan:defer'
        # unfan:reuse (main session): copies are reset once in tick 0 (a reset tick of the outer preparation),
        # fanned out before and unfanned after every layer and never measured.  An X error on a copy makes its
        # group's controls wrong in the following layers, i.e. a common C-hat on that group per layer, which the
        # catalyst detects (no group contains a logical support) or which cancels in pairs; a Z error on a copy
        # while it is entangled is a Z error on the column qubit, exactly as for flagged copies.
        self.reuse = strip == 'unfan:reuse'
        npool = 1
        if strip.startswith('unfan') and not self.defer:
            npool = 2
        if self.reuse:
            npool = int(k.get('npool') or 1)
        elif strip == 'unfan' and k.get('npool_unfan'):
            npool = int(k['npool_unfan'])      # c22: fresh copies per layer with more pools (pipelined layers)
        self.pools = []
        self.keep = None
        if k.get('keep_copy'):
            if not self.reuse or n != 3:
                raise ValueError('keep_copy needs strip unfan:reuse and seq:3 control')
            self.keep = [c.qubit('k%d' % r) for r in range(self.w)]
        self.wit = None
        if k.get('witness'):
            if not self.reuse or n != 3 or self.keep is not None:
                raise ValueError('witness needs strip unfan:reuse, seq:3 control and no keep_copy')
            self.wit = [c.qubit('w%d' % r) for r in range(self.w)]
            self.wit_ready = 0
            # witness='keep': the witness also controls its group in gate 2 (a column change between the gates is then
            # a partial flip in gate 2 as well) and is unfanned first after the gate-2 layer
            self.wit_keep = (k.get('witness') == 'keep')
        nfirst = 2 if self.keep is not None else 1
        if not self.defer:
            for pi in range(npool):
                self.pools.append(dict(copies=[c.qubit('p%d_c%d' % (pi, i)) for i in range(nfirst, n)], free=0))
        if self.reuse:
            cps = [q for pl in self.pools for q in pl['copies']] + (list(self.keep) if self.keep else []) + \
                (list(self.wit) if self.wit else [])
            late = k.get('copy_reset') == 'late' and self.keep is None and self.wit is None
            if cps and not late:
                c.op(0, 'R', cps)
            for pl in self.pools:
                pl['free'] = 1
                # pass72b copy_reset='late': each pool is reset just before its first fan-out (in a tick that already
                # resets or measures when colz_align is on), so its copies do not idle from tick 0
                pl['reset_pending'] = late
        self.deferred_flags = []
        self.layer_count = 0

    def jit_block(self, r, t_need):
        """Allocate/choose copies for block r; returns (block, t_cc_min) = earliest CC tick."""
        c, oc = self.c, self.oc
        n = self.nctrl
        D = B.fanout_depth(n)
        if self.defer:
            copies = [c.qubit('j%d_c%d' % (self.layer_count, i)) for i in range(1, n)]
            pool = dict(copies=copies, free=0)
        else:
            pool = self.pools[self.layer_count % len(self.pools)]
        self.layer_count += 1
        cps = pool['copies'] if self.keep is None else [self.keep[r]] + list(pool['copies'])
        if getattr(self, 'wit', None) is not None and (getattr(self, '_cur_gate', 0) == 0 or self.wit_keep):
            cps = [self.wit[r], pool['copies'][1]]
        b = B.alloc_block(c, r, oc['data_ids'][oc['column'][r]], n, inner=False, copies=cps)
        # column qubit free?
        t_col = self.col_free.get(r, 0)
        reset_tick = 0 if getattr(self, 'reuse', False) else 1
        t_cc = max(t_need, (pool['free'] + D + reset_tick) if D > 0 else pool['free'], t_col + D)
        return b, pool, t_cc

    # ---------------------------------------------------------------- gates
    def gates(self, t_ready):
        c, k, cat = self.c, self.k, self.cat
        w = self.w
        jit = k['blocks'] == 'jit' and self.family != 'shor'
        if not hasattr(self, 'col_free'):
            self.col_free = {}
        self.q_busy_until = 0       # upfront blocks: a qubit-side round in flight (next CC waits)
        last_cc = None
        layers = []
        L = 0
        every = int(k.get('cat_every', 1) or 1)
        pipe = bool(k.get('pipe', False))
        double = bool(k.get('cat_double', False))
        t_cat_free = t_ready          # all CC ops issued so far are done before this tick
        self._gates_t0 = t_ready
        for g in (0, 1):
            for r in range(w):
                if jit:
                    self._cur_gate = g
                    b, pool, t_cc = self.jit_block(r, t_ready)
                    D = B.fanout_depth(self.nctrl)
                    if k.get('colz'):
                        # pass72b: the column's checks are measured right before its fan-out
                        t_cc = self.colz_pre(r, t_cc - D, g) + D
                    if getattr(self, 'wit', None) is not None and (g == 0 or self.wit_keep):
                        if g == 0:
                            c.op(t_cc - 2, 'CX', [b['qubits'][0], b['qubits'][1]])
                        c.op(t_cc - 1, 'CX', [b['qubits'][0], b['qubits'][2]])
                    elif self.keep is not None:
                        # gate 1: col -> kept copy, then col -> pool copy; gate 2: col -> pool copy only
                        if g == 0:
                            c.op(t_cc - 2, 'CX', [b['qubits'][0], b['qubits'][1]])
                        c.op(t_cc - 1, 'CX', [b['qubits'][0], b['qubits'][2]])
                    elif D > 0:
                        tf = t_cc - D
                        if self.k.get('tight') and self.reuse and not k.get('colz'):
                            # early_fo (set 2): the fan-out may start in the measurement tick of the round that
                            # precedes the gate (the column is then busy, not idling at the resonator rate)
                            floor_t = 0 if self.k.get('early_fo') else self._gates_t0
                            tf = max(self.col_free.get(r, self._gates_t0), floor_t,
                                     pool['free'] if pool['free'] < 10 ** 8 else 0)
                            tf = min(tf, t_cc - D)
                        if self.reuse and pool.get('reset_pending'):
                            cps_ = list(pool['copies'])
                            tr = tf - 1
                            if k.get('colz_align'):
                                for t_ in range(tf - 1, max(-1, tf - 1 - int(k.get('colz_align_wait', 8))), -1):
                                    if self._rm_tick(t_) and all(not (set(cps_) & self._busy_q(u))
                                                                 for u in range(t_, tf)):
                                        tr = t_
                                        break
                            c.op(tr, 'R', cps_)
                            pool['reset_pending'] = False
                        B.emit_fanout(c, None if self.reuse else t_cc - D - 1, tf, [b])
                        self._last_tf = tf
                    if g == 0:
                        self.t_fanout[r] = t_cc - D
                    else:
                        self.t_ref[r] = t_cc - D
                else:
                    b = self.blocks[r]
                    t_cc = max(t_ready, self.q_busy_until)
                if self.groups is None:
                    t_after = B.emit_layer_spatial(c, t_cc, b, cat.data)
                else:
                    t_after = B.emit_layer_seq(c, t_cc, b, self.groups, cat.data)
                last_cc = max(last_cc if last_cc is not None else -1, t_after - 1)
                t_cat_free = max(t_cat_free, t_after)
                layers.append(dict(gate=g, r=r, t0=t_cc, t1=t_after,
                                   tf=int(getattr(self, '_last_tf', t_cc - B.fanout_depth(self.nctrl)))))
                self._last_tf = t_cc - B.fanout_depth(self.nctrl)
                if jit:
                    self._cur_gate = g
                    self.col_free[r] = self.jit_strip(b, pool, t_after)
                    # X errors on column qubit r between its gate-1 fan-out and its gate-2 strip always end in a
                    # rejection (partial or single-gate control flips); post-processing uses this window
                    if not hasattr(self, 'rej_windows'):
                        self.rej_windows = {}
                    if g == 0:
                        self.rej_windows[r] = [int(t_cc - B.fanout_depth(self.nctrl)), None]
                    else:
                        self.rej_windows[r][1] = int(self.col_free[r])
                is_last = (g == 1 and r == w - 1)
                L += 1
                pat = k.get('cat_pattern')
                # pass72b cat_pattern: the layer positions r (0-based, the same in both gates) after which a catalyst
                # cycle runs; replaces cat_every
                cyc = (r in [int(x) for x in pat]) if pat is not None else (L % every == 0)
                if is_last:
                    t_ready = cat.ec_round(t_cat_free) if k['last_ec'] else t_cat_free
                    t_cat_free = t_ready
                elif cyc:
                    t_ready = cat.ec_round(t_cat_free)
                    if double:
                        t_ready = cat.ec_round(t_ready)
                    # pass72b cat_meas_cc: the next layer's CC may use the cycle's measurement tick (the catalyst data
                    # are idle there); not before the shift or another cycle, whose ancilla reset sits in that tick
                    if (k.get('cat_meas_cc') and r < w - 1 and getattr(cat, 'last_mtick', None) is not None
                            and cat.last_mtick == t_ready - 1):
                        t_ready -= 1
                    t_cat_free = t_ready
                else:
                    t_ready = (t_cc + 1) if pipe else t_after
                if jit and k.get('colz'):
                    # pass72b: the column's checks are measured again right after its unfan (placed after the
                    # catalyst cycle, so that colz_align can share that cycle's measurement tick). The last column
                    # of gate 1 uses the full round between the gates instead (colz_fmid_post).
                    nf = int(k.get('colz_fmid_cols', 2)) if (self.oec.get('fmid') and k.get('colz_fmid_post', True)) \
                        else 0
                    if g == 0 and r >= w - nf:
                        # decided after the gate: the full round between the gates may measure these columns
                        self._flush_posts()
                        self._deferred_post = getattr(self, '_deferred_post', []) + [(r, int(self.col_free[r]))]
                    elif k.get('colz_post_defer'):
                        # pass72b colz_post_defer: this layer's round is placed after the next layer's catalyst
                        # cycle, so that colz_align can put its measurement into that cycle's measurement tick
                        self._flush_posts()
                        self._post_queue = [(r, int(self.col_free[r]), g)]
                    else:
                        self.col_free[r] = self.colz_post(r, self.col_free[r], g)
                if not is_last:
                    self.between_layers(g, r, t_after, jit)
            if jit and k.get('colz'):
                self._flush_posts()
            if g == 0:
                if jit and k.get('colz'):
                    self._resolve_fmid_posts()
                if self.oec.get('zmid'):
                    self.zmid_rounds(last_cc + 1, jit)
                t0s = max(t_ready, t_cat_free)
                if k.get('shift_meas') and getattr(cat, 'last_mtick', None) is not None and cat.last_mtick == t0s - 1:
                    # pass72b, as R8S: the shift goes into the measurement tick of the cycle before it
                    cat.shift(t0s - 1)
                    self.ph('shift', t0s - 1, t0s, in_meas_tick=True)
                    t_ready = t0s
                else:
                    t_ready = cat.shift(t0s)
                    self.ph('shift', t0s, t_ready)
                t_cat_free = t_ready
        end = k.get('cat_end', 'none')
        if end in ('z', 'full'):
            t0e = t_ready
            t_ready = cat.ec_round(t_ready, types=('Z',) if end == 'z' else ('X', 'Z'))
            self.ph('cat_end_cycle', t0e, t_ready, kind=end)
        elif end != 'none':
            raise ValueError('unknown cat_end %r' % end)
        if k.get('copy_flags'):
            if not getattr(self, 'reuse', False):
                raise ValueError('copy_flags needs strip unfan:reuse')
            # all copies are measured together in the first tick after the last unfan that already holds a
            # measurement (a new measurement tick would add the resonator idle of every other qubit)
            self.cpf_dets = []
            meas = ('M', 'MX', 'MR', 'TM', 'TMX')
            if k.get('copy_flags') == 'early':
                # main session 2026-10-06: each pool's copies are measured in the first tick at or after that pool's
                # last unfan that already holds a qubit-module measurement (no new resonator-idle tick), so a copy
                # is not exposed after its last use
                groups = [(int(pl['free']), list(pl['copies'])) for pl in self.pools]
            else:
                groups = [(max(int(pl['free']) for pl in self.pools), [q for pl in self.pools for q in pl['copies']])]
            for t_free, qs in groups:
                if k.get('copy_flags') == 'early':
                    mt = sorted(t for t, ops in c._ticks.items() if t >= t_free and any(
                        o.name in meas and any(m_ == 'Q' for m_, a in o.qudits()) for o in ops))
                else:       # v5 rule, kept bit for bit: the first tick with any measurement
                    mt = sorted(t for t, ops in c._ticks.items() if t >= t_free and any(o.name in meas for o in ops))
                tcf = None
                for t in mt:
                    busy = set()
                    for o in c._ticks[t]:
                        busy.update(a for m_, a in o.qudits() if m_ == 'Q')
                    if not (busy & set(qs)):
                        tcf = t
                        break
                    if k.get('copy_flags') != 'early':
                        break
                shared = tcf is not None
                if tcf is None:
                    tcf = t_free
                recs = list(c.op(tcf, 'M', list(qs)))
                self.cpf_dets += [c.detector([(1, rr)], kind='Q', tags=('PS', 'ZS', 'CPF', 'PASS')) for rr in recs]
                self.ph('copy_flags', tcf, tcf + 1, n=len(qs), shared_meas_tick=shared)
                # pass72b cpf_nowait: the catalyst does not wait for the copy flags (qubit measurements that do not
                # touch it); the ideal final round still starts after them
                self._cpf_last = max(getattr(self, '_cpf_last', 0), tcf + 1)
                if not k.get('cpf_nowait'):
                    t_ready = max(t_ready, tcf + 1)
        if getattr(self, 'wit', None) is not None:
            tw = self.wit_ready
            recs = list(c.op(tw, 'M', list(self.wit)))
            self.wit_dets = [c.detector([(1, rr)], kind='Q', tags=('PS', 'ZS', 'WIT', 'PASS')) for rr in recs]
            self.ph('witness_measure', tw, tw + 1)
            t_ready = max(t_ready, tw + 1)
        self.layers = layers
        self.ph('gates', layers[0]['t0'], t_ready, layers=len(layers))
        return t_ready, last_cc

    # ---------------------------------------------------------------- pass72b: colz rounds
    def _note_full(self, t0):
        """A full depth-7 round from t0: CX slots t0+1..t0+7, every column's Z-check CNOTs at t0+3..t0+5."""
        if not hasattr(self, 'full_windows'):
            self.full_windows = []
            self.last_qz = {}
        self.full_windows.append((t0 + 1, t0 + 7))
        for r in range(len(self.oc['column'])):
            self.last_qz[r] = max(self.last_qz.get(r, -10), t0 + 5)

    def _colz_init(self):
        if getattr(self, '_colz_ready', False):
            return
        HZ = np.array(self.oc['HZ'], dtype=np.uint8)
        sched = self.oc['sched']['Z']
        self.colz_checks, self.colz_slots = {}, {}
        for r, q in enumerate(self.oc['column']):
            self.colz_checks[r] = [int(a) for a in np.flatnonzero(HZ[:, q])]
            self.colz_slots[r] = sorted(k for a in self.colz_checks[r] for k, qq in sched[a] if qq == q)
        if not hasattr(self, 'full_windows'):
            self.full_windows, self.last_qz = [], {}
        self.colz_log = []
        self.colz_windows = []      # (t0, t_meas) of every colz round: no full round may overlap them
        self._colz_ready = True

    def _busy_q(self, t):
        s = set()
        for op in self.c._ticks.get(t, []):
            for m, a in op.qudits():
                if m == 'Q':
                    s.add(a)
        for it in self.c._before.get(t, []):
            if it[0] == 'CQ':
                for rec, q in it[2]:
                    s.add(int(q))
        return s

    def _rm_tick(self, t):
        """does tick t already hold a noisy reset or measurement (global resonator rule)?"""
        rm = ('R', 'RX', 'M', 'MX', 'TR', 'TRX', 'TM', 'TMX')
        return any(op.name in rm and not op.noiseless for op in self.c._ticks.get(t, []))

    def _colz_plan(self, r, t0, align=False):
        """(tz, tm) if a Z-only depth-7 round of column r's checks with CX slots at t0+1..t0+6 fits, else None."""
        oc = self.oc
        sched = oc['sched']['Z']
        anc = [oc['zanc_ids'][a] for a in self.colz_checks[r]]
        lo, hi = t0 + 1, t0 + 6
        for (a0, a1) in self.full_windows:
            if not (hi < a0 or a1 < lo):
                return None
        # CX slots
        for a in self.colz_checks[r]:
            an = oc['zanc_ids'][a]
            for k, q in sched[a]:
                busy = self._busy_q(t0 + k)
                if oc['data_ids'][q] in busy or an in busy:
                    return None
        # ancilla reset: one tick after its last measurement at the earliest, at t0 at the latest
        earliest = max(O._LAST_MEAS.get(an, -10) + 1 for an in anc)
        if earliest > t0:
            return None
        cand_r = [t0]
        if align:
            cand_r = [t for t in range(t0, earliest - 1, -1) if self._rm_tick(t)] + [t0]
        tz = None
        for t in cand_r:
            if not (set(anc) & self._busy_q(t)) and all(not (set(anc) & self._busy_q(u)) for u in range(t + 1, t0 + 1)):
                tz = t
                break
        if tz is None:
            return None
        cand_m = [t0 + 7]
        if align:
            cand_m = [t for t in range(t0 + 7, t0 + 7 + self.k.get('colz_align_wait', 8)) if self._rm_tick(t)] + [t0 + 7]
        tm = None
        for t in cand_m:
            if all(not (set(anc) & self._busy_q(u)) for u in range(t0 + 7, t + 1)):
                tm = t
                break
        if tm is None:
            return None
        return tz, tm

    def _colz_emit(self, r, t0, tz, tm, kind, gate):
        """emit the round: R(Z anc) at tz, CX slots t0+1..t0+6, M(Z anc) at tm; difference detectors (PASS)."""
        c, oc = self.c, self.oc
        sched = oc['sched']['Z']
        anc = [oc['zanc_ids'][a] for a in self.colz_checks[r]]
        c.op(tz, 'R', anc)
        self._colz_rm = getattr(self, '_colz_rm', [])
        self._colz_rm.append(('R', tz, c._ticks[tz][-1]))
        for k in range(1, 7):
            pairs = []
            for a in self.colz_checks[r]:
                for kk, q in sched[a]:
                    if kk == k:
                        pairs += [oc['data_ids'][q], oc['zanc_ids'][a]]
            if pairs:
                c.op(t0 + k, 'CX', pairs)
        recs = list(c.op(tm, 'M', anc))
        self._colz_rm.append(('M', tm, c._ticks[tm][-1]))
        for an in anc:
            O._LAST_MEAS[an] = tm
        for a, rr in zip(self.colz_checks[r], recs):
            self.tr.update(('Z', a), rr, self.tags('ZS', 'PASS'), mode='diff')
        self.colz_windows.append((tz, tm))
        self.last_qz[r] = t0 + max(self.colz_slots[r])
        return recs

    def colz_pre(self, r, F_min, gate):
        """Place the round before column r's layer. Returns the fan-out tick F >= F_min."""
        self._colz_init()
        k = self.k
        smax = max(self.colz_slots[r])           # column's last Z-check CNOT slot (5)
        for F in range(F_min, F_min + int(k.get('colz_search', 40))):
            if F - 1 - self.last_qz.get(r, -100) <= int(k.get('colz_slack', 0)) and self.last_qz.get(r, -100) < F:
                self.colz_log.append(dict(kind='pre', gate=gate, r=r, skipped=True, F=F, F_min=F_min,
                                          last_qz=self.last_qz[r], window=F - 1 - self.last_qz[r]))
                return F
            t0 = F - smax - 1
            if t0 < 0 or t0 + min(self.colz_slots[r]) < self.col_free.get(r, 0):
                continue
            plan = self._colz_plan(r, t0, align=bool(k.get('colz_align')))
            if plan is None:
                continue
            tz, tm = plan
            self._colz_emit(r, t0, tz, tm, 'pre', gate)
            self.colz_log.append(dict(kind='pre', gate=gate, r=r, skipped=False, F=F, F_min=F_min, t0=t0, tz=tz,
                                      tm=tm, window=F - 1 - (t0 + smax)))
            return F
        raise RuntimeError('colz_pre: no slot for column %d gate %d from %d' % (r, gate, F_min))

    def colz_post(self, r, t_free, gate):
        """Place the round after column r's layer (its first Z-check CNOT at t_free at the earliest). Returns the
        tick from which the column qubit is free again."""
        self._colz_init()
        k = self.k
        smin, smax = min(self.colz_slots[r]), max(self.colz_slots[r])
        for t0 in range(t_free - smin, t_free - smin + int(k.get('colz_search', 40))):
            plan = self._colz_plan(r, t0, align=bool(k.get('colz_align')))
            if plan is None:
                continue
            tz, tm = plan
            self._colz_emit(r, t0, tz, tm, 'post', gate)
            self.colz_log.append(dict(kind='post', gate=gate, r=r, t_free=t_free, t0=t0, tz=tz, tm=tm,
                                      window=t0 + smin - t_free))
            return t0 + smax + 1
        raise RuntimeError('colz_post: no slot for column %d gate %d from %d' % (r, gate, t_free))

    def colz_rm_align(self):
        """pass72b (SI1000, global resonator rule): after the whole pass is placed, move every colz reset to the latest
        and every colz measurement to the earliest tick that already resets or measures something other than a colz
        ancilla, as long as the ancillas do nothing in between. A tick that held only colz resets or measurements then
        holds none, so the resonator error of every idle qudit in it goes away. The measurement waits at most
        colz_rm_wait ticks."""
        c = self.c
        rmn = ('R', 'RX', 'M', 'MX', 'TR', 'TRX', 'TM', 'TMX')
        mine = set(id(op) for _, _, op in self._colz_rm)
        anchor = set(t for t, ops in c._ticks.items() if any(op.name in rmn and not op.noiseless and id(op) not in mine
                                                             for op in ops))
        last = max(c._ticks)

        def busy(q, t):
            return any(('Q', q) in op.qudits() for op in c._ticks.get(t, []))
        wait = int(self.k.get('colz_rm_wait', 10))
        moved = dict(R=0, M=0)
        for kind, t0, op in sorted(self._colz_rm, key=lambda x: x[1]):
            qs = list(op.targets)
            if t0 in anchor:
                continue
            if kind == 'M':
                cands = range(t0 + 1, min(last, t0 + wait) + 1)
            else:
                cands = range(t0 - 1, max(-1, t0 - 40), -1)
            for t in cands:
                if any(busy(q, t) for q in qs):
                    break
                if t in c._noiseless_ticks:
                    break
                if t in anchor:
                    c._ticks[t0].remove(op)
                    c._ticks[t].append(op)
                    moved[kind] += 1
                    break
        self.colz_rm_moved = moved

    def _flush_posts(self):
        for (r, tf, g) in getattr(self, '_post_queue', []):
            self.col_free[r] = self.colz_post(r, tf, g)
        self._post_queue = []

    def _resolve_fmid_posts(self):
        """The last gate-1 columns whose colz round after the layer was deferred: the full round between the gates
        measures their checks if it can start with every such window <= colz_slack; otherwise the earliest deferred
        column gets its own round and we try again with the rest."""
        dl = list(getattr(self, '_deferred_post', []))
        slack = int(self.k.get('colz_slack', 0))
        self._fmid_post = []
        while dl:
            t_f = self._fmid_t0()
            if all(t_f + min(self.colz_slots[r]) - tf <= slack for r, tf in dl):
                self._fmid_post = dl
                return
            r, tf = dl.pop(0)
            self.col_free[r] = self.colz_post(r, tf, 0)

    def _fmid_t0(self):
        """earliest start of the full round between the gates when it takes the last gate-1 column's colz round:
        every column qubit free at its first slot in a full round, every colz round measured."""
        sx = self.oc['sched']['full']
        t = max(getattr(self, '_last_round_end', 0), self.colz_done_tick())
        for r, q in enumerate(self.oc['column']):
            ks = [kk for a in range(len(sx['X'])) for kk, qq in sx['X'][a] if qq == q] + \
                 [kk for a in range(len(sx['Z'])) for kk, qq in sx['Z'][a] if qq == q]
            t = max(t, self.col_free[r] - min(ks))
        return t

    def colz_done_tick(self):
        """first tick at which a full round may reset its ancillas after every colz round."""
        if not getattr(self, '_colz_ready', False) or not self.colz_windows:
            return 0
        return max(tm for tz, tm in self.colz_windows) + 1

    def _round_start(self, t, jit):
        if jit:
            return max([t] + list(self.col_free.values()))
        return max(t, self.q_busy_until)

    def _round_done(self, t_end, jit):
        if jit:
            for r in range(self.w):
                self.col_free[r] = max(self.col_free.get(r, 0), t_end)
        else:
            self.q_busy_until = max(self.q_busy_until, t_end)

    def jit_strip(self, b, pool, t_after):
        """Strip a JIT block after its layer; returns the tick from which the column qubit is free."""
        c, k = self.c, self.k
        strip = k['strip']
        if b['n'] == 1:
            pool['free'] = t_after
            return t_after
        if strip == 'mx':
            recs, tn = B.emit_strip_mx(c, t_after, [b])
            pool['free'] = t_after + 1
            return t_after + 1          # the column's CQZ happens at t_after + 1 before ops: free from there
        if getattr(self, 'wit', None) is not None:
            if getattr(self, '_cur_gate', 0) == 0:
                # gate 1: unfan the pool copy, the witness stays entangled
                c.op(t_after, 'CX', [b['qubits'][0], b['qubits'][2]])
                pool['free'] = t_after + 1
                return t_after + 1
            if self.wit_keep:
                # witness first (right after the column's last CC), then the pool copy
                c.op(t_after, 'CX', [b['qubits'][0], self.wit[b['r']]])
                c.op(t_after + 1, 'CX', [b['qubits'][0], b['qubits'][2]])
                pool['free'] = t_after + 2
                self.wit_ready = max(self.wit_ready, t_after + 1)
                return t_after + 2
            tn = B.emit_unfan(c, t_after, [b])
            pool['free'] = tn
            c.op(tn, 'CX', [b['qubits'][0], self.wit[b['r']]])
            self.wit_ready = max(self.wit_ready, tn + 1)
            return tn + 1
        if getattr(self, 'keep', None) is not None:
            # unfan the pool copy after every layer; the kept copy only after gate 2
            c.op(t_after, 'CX', [b['qubits'][0], b['qubits'][2]])
            pool['free'] = t_after + 1
            if getattr(self, '_cur_gate', 0) == 1:
                c.op(t_after + 1, 'CX', [b['qubits'][0], b['qubits'][1]])
                return t_after + 2
            return t_after + 1
        tn = B.emit_unfan(c, t_after, [b])
        if strip == 'unfan:reuse':
            pool['free'] = tn
            return tn
        if strip == 'unfan':
            recs, dets = B.emit_flags(c, tn, [b], tags=('PS', 'ZS', 'FLAG', 'PASS'))
            pool['free'] = tn + 1
        else:
            self.deferred_flags += b['qubits'][1:]
            pool['free'] = 10 ** 9
        return tn

    def between_layers(self, g, r, t_after, jit):
        """zevery / nonstraddle rounds after layer r of gate g (run in parallel with the catalyst round)."""
        oc = self.oc
        L = self.oec.get('zevery')
        if self.oec.get('nonstraddle'):
            tq0 = self._round_start(t_after, jit)
            done = r + 1
            xs = [a for a, m in enumerate(oc['xmask']) if sum(m[:done]) % 2 == 0]
            t = self.full_round(tq0, 'PASS', xsubset=xs)
            self._round_done(t, jit)
            self.ph('nonstraddle_round', tq0, t, gate=g, after_layer=r,
                    omitted=[a for a in range(len(oc['xmask'])) if a not in xs])
        elif L and (r + 1) % L == 0:
            if self.k.get('zskip_end') and g == 0 and r == self.w - 1 and self.oec.get('zmid'):
                return
            tq0 = max(self._round_start(t_after, jit), getattr(self, '_last_round_end', 0))
            tight = bool(self.k.get('tight')) and jit
            rt = None
            if tight:
                # resets inside the group's last layer (its columns are busy with CCs then), after the previous round
                rt = max(t_after - 2, getattr(self, '_last_round_end', 0))
                rt = min(rt, tq0)
            subset = None
            if self.k.get('zlocal'):
                HZ = np.array(self.oc['HZ'], dtype=np.uint8)
                subset = [a for a in range(HZ.shape[0]) if HZ[a, list(self.oc['column'])].any()]
            if self.k.get('zevery_full') and jit:
                if subset is not None:
                    raise ValueError('zevery_full and zlocal are exclusive')
                done = r + 1
                xs = [a for a, m in enumerate(self.oc['xmask']) if sum(m[:done]) % 2 == 0]
                t = self.full_round(tq0, 'PASS', xsubset=xs, reset_tick=rt)
            elif jit or self.family == 'shor':
                _, t = self.zround_outer(tq0, 'PASS', reset_tick=rt, subset=subset)
            else:
                t = self.expanded_round(tq0, 'PASS', self.blocks)
            self._last_round_end = t
            full_d7 = self.d7 and self.k.get('zevery_full') and jit
            self._round_done(t - 1 if (tight and not full_d7) else t, jit)
            self.ph('zevery_round', tq0, t, gate=g, after_layer=r, reset_tick=rt)

    def zmid_rounds(self, t0, jit):
        t = max(self._round_start(t0, jit), getattr(self, '_last_round_end', 0), self.colz_done_tick())
        fp = getattr(self, '_fmid_post', None)
        if fp and self.oec.get('fmid') and jit:
            # pass72b colz_fmid_post: the full round starts as soon as every column qubit is free at its first slot in
            # the round (so the last columns of gate 1 get their Z checks right after their unfan) and every colz
            # round is measured
            t = max(t0, self._fmid_t0())
            for r5, tfree in fp:
                self.colz_log.append(dict(kind='post', gate=0, r=r5, via='fmid', t_free=tfree, t0=t,
                                          window=t + min(self.colz_slots[r5]) - tfree))
        t_start = t
        tight = bool(self.k.get('tight')) and jit
        for _ in range(self.oec['zmid']):
            if self.oec.get('fmid'):
                if getattr(self, 'wit', None) is not None or getattr(self, 'keep', None) is not None:
                    raise ValueError('fmid rounds need disentangled column qubits (no witness or kept copy)')
                t = self.full_round(t, 'PASS')
            elif jit or self.family == 'shor':
                _, t = self.zround_outer(t, 'PASS')
            else:
                t = self.expanded_round(t, 'PASS', self.blocks)
        self._last_round_end = t
        full_d7 = self.d7 and self.oec.get('fmid')
        self._round_done(t - 1 if (tight and not full_d7) else t, jit)
        self.ph('zmid_rounds', t_start, t, rounds=self.oec['zmid'])
        return t

    # ---------------------------------------------------------------- strip and outer EC
    def finish_qubits(self, t_last_cc, t_after_final=0):
        c, k = self.c, self.k
        t = t_last_cc + 1
        t = max(t, self.q_busy_until)
        if self.family != 'shor' and k['blocks'] == 'jit':
            t = max([t] + list(self.col_free.values()))
        if self.family != 'shor' and k['blocks'] == 'upfront':
            if k['strip'] == 'mx':
                recs, tn = B.emit_strip_mx(c, t, self.blocks)
                self.ph('strip_mx', t, tn)
                t_ec = t            # R of the first round shares the MX tick, CX from t+1 (after the CQZ)
            else:
                tn = B.emit_unfan(c, t, self.blocks)
                if k['strip'] == 'unfan':
                    B.emit_flags(c, tn, self.blocks, tags=('PS', 'ZS', 'FLAG', 'PASS'))
                else:
                    self.deferred_flags = [q for b in self.blocks for q in b['qubits'][1:]]
                self.ph('strip_unfan', t, tn + 1)
                t_ec = tn - 1 if tn > t else tn
        else:
            t_ec = t
            if self.family != 'shor':
                t_ec = max([t] + list(getattr(self, 'col_free', {}).values()))
        if k['final_rounds'] > 0:
            t_ec = max(t_ec, t_after_final)
        t0 = t_ec
        for rnd in range(k['final_rounds']):
            t_ec = self.full_round(t_ec, 'PASS')
        self.ph('outer_ec', t0, t_ec, rounds=k['final_rounds'])
        return t_ec

    # ---------------------------------------------------------------- metadata
    def finish_meta(self):
        c, k, oc = self.c, self.k, self.oc
        dets = c.detectors
        stages = {}
        for d in dets:
            tg = d['tags']
            st = next((s for s in ('OPREP', 'CPREP', 'PASS', 'FINAL') if s in tg), 'OTHER')
            stages.setdefault(st, []).append(d['id'])
        meta = dict(
            format='protosim-protocol-v1', set=self.set_id, variant=self.variant_name, knobs=self.k,
            noise=self.noise, p=self.p, deff=self.deff,
            outer=dict(name=oc['name'], family=oc['family'], n=oc['n'], k=oc['k'], d=oc['d'],
                       column=oc['column'], w=self.w),
            catalyst=dict(kind=self.k['catalyst'], mode=self.k['cat_mode'], n2=self.n2,
                          resources=self.cat.resources()),
            nctrl=self.nctrl, groups=self.groups,
            t_ref={str(r): int(t) for r, t in self.t_ref.items()},
            t_fanout={str(r): int(t) for r, t in getattr(self, 't_fanout', {}).items()},
            window_start=int(self.window_start), chains=self.tr.chains_json(),
            blocks_ids={str(bb['r']): bb['qubits'] for bb in getattr(self, 'blocks', [])} if (self.k['blocks'] == 'upfront' or self.family == 'shor') else {},
            layers=getattr(self, 'layers', []), phases=self.phases, rtdec=self.rt,
            rej_windows={str(r): v for r, v in getattr(self, 'rej_windows', {}).items()},
            detector_stages={s: v for s, v in stages.items()},
            ndet=len(dets), nqubits_alloc=c.nq, nqutrits_alloc=c.nt, ticks_orig=self.t_end,
            cat_final=c.meta.get('catalyst'),
            colz=getattr(self, 'colz_log', []), colz_rm_moved=getattr(self, 'colz_rm_moved', None),
        )
        c.meta['protocol'] = meta
        self.meta = meta


def build_protocol(set_id, variant='baseline', noise='SD6', p=1e-3, path=None, resonator='module', merge_1q=None):
    # SI1000 production merges consecutive one-qudit sub-ticks (as the threshold study did); SD6 has nothing to merge
    if merge_1q is None:
        merge_1q = (noise == 'SI1000')
    b = _Builder(set_id, variant, noise, p)
    c = b.build()
    meta = b.meta
    if b.k.get('alap_resets'):
        from core.alap import alap_resets
        meta['alap'] = alap_resets(c)
    if path:
        os.makedirs(os.path.dirname(os.path.abspath(path)), exist_ok=True)
        wm = c.write(path, NoiseModel(noise, p, resonator=resonator, merge_1q=merge_1q))
        meta['written'] = dict(path=path, ntick=wm.get('ntick'), nloc=wm.get('nloc'),
                               peak_qubits=max(x[0] for x in wm['live_counts']),
                               peak_qutrits=max(x[1] for x in wm['live_counts']),
                               qudit_ticks=[sum(x[0] for x in wm['live_counts']),
                                            sum(x[1] for x in wm['live_counts'])])
        with open(path[:-4] + '.protocol.json', 'w') as f:
            json.dump(meta, f, indent=1, default=str)
    return c, meta


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument('--set', type=int, required=True)
    ap.add_argument('--variant', default='baseline')
    ap.add_argument('--noise', default='SD6')
    ap.add_argument('--p', type=float, default=1e-3)
    ap.add_argument('--out', default=os.path.join(HERE, 'out'))
    ap.add_argument('--name', default=None)
    a = ap.parse_args(argv)
    name = a.name or 'set%d_%s_%s_%g' % (a.set, a.variant if a.variant in PRESETS or a.variant == 'baseline'
                                        else 'custom', a.noise, a.p)
    path = os.path.join(a.out, name + '.pir')
    c, meta = build_protocol(a.set, a.variant, a.noise, a.p, path=path)
    print(json.dumps(meta['written'], indent=None))


if __name__ == '__main__':
    main()
