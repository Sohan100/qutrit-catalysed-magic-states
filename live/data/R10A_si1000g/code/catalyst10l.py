"""Catalyst gadgets for protosim (agent G2): preparation, error-correction round, shift, final check.

    from gadgets.catalyst import Catalyst
    cat = Catalyst(circ, 'golay_steane', 'correct', 'SD6')
    t = cat.prepare(0)              # returns the first tick after the gadget (exclusive end)
    t = cat.ec_round(t)             # one R_c
    t = cat.shift(t)                # physical X_L
    t = cat.final_check(t)          # TMX on all data, QLINK_FINAL
    cat.data                        # catalyst data qutrit ids in code order (CC layer targets)

kind: 'golay_steane' (golay_11_1_5), 'qr19_steane' (qr_19_1_6), 'colour7_steane' (colour_7_1_3) or
'qsurf:dX:dZ' (codes/qsurf_<dX>x<dZ>.json). mode: 'correct' (real-time lookup decoding and a correction
tick after every round) or 'detect' (PS detectors on every syndrome, no correction).

Every gadget method takes the first tick it may use and returns the first tick after it. Gadgets only
touch the catalyst's own qutrits, so other gadgets may share those ticks. Tick layouts (SD6 form, before
E's SI1000 compilation) are in README_catalyst.md and in `Catalyst.layout`.

Optional keyword arguments of the constructor (all documented in README_catalyst.md):
  name='cat'              prefix of qutrit names and QLINK_CAT group ids
  set_catalyst=True       call circ.set_catalyst(code, data, init='plus')
  cat_prep_cycles=2       qsurf: syndrome cycles in the preparation
  prep_ps=True            qsurf: PS tag on the preparation detectors (cycle consistency)
  correction_tick=True    correct mode: a tick of one-qutrit gate slots ('TI') on all data after every
                          real-time decoding; False applies the lookup correction as a pure frame update
                          (the threshold study's convention, used for the memory comparison)
  max_attempts=50         offline factory attempts before the engine flags the shot
  noiseless_logical=False write the Z_L gates of the preparation and the X_L gates of the shift with
                          noiseless=True (ideal logical bookkeeping, for tests). The engine applies
                          TX/TXI/TZ/TZI on catalyst data to Q (core/API_CHANGES.md, G2.1)
  confirm='auto'          qsurf, correct mode: real-time lookup only when the cycle syndrome repeats.
                          'repeat' writes the condition as RTDEC require_zero (rec_k - rec_{k-1} = 0 in that
                          sector), 'expr' writes it into the syndrome digits with MODE expressions and one
                          noiseless constant-1 record (works with any builder that has E's expression syntax),
                          'auto' picks 'repeat' if the builder's rtdec accepts require_zero, else 'expr'.
                          'none' decodes every cycle's raw syndrome, which is NOT single-fault safe
                          (comparison only, see README_catalyst.md)
"""
import os
import sys

import numpy as np

HERE = os.path.expanduser('~/mnt/qcat/root/home/claude/work/protosim/gadgets')   # R10A copy: imports resolve in the protosim tree
ROOT = os.path.normpath(os.path.join(HERE, '..'))
sys.path.insert(0, os.path.join(ROOT, 'codes'))
sys.path.insert(0, HERE)
from codetools import arrays, load_code, propose_groups, contains_logical_support  # noqa: E402
from encoders import Factory  # noqa: E402
from luts import build_lut, LUT  # noqa: E402

STEANE_KINDS = {'golay_steane': 'golay_11_1_5', 'qr19_steane': 'qr_19_1_6', 'colour7_steane': 'colour_7_1_3'}


def parse_kind(kind):
    if kind in STEANE_KINDS:
        return 'steane', STEANE_KINDS[kind]
    if kind.startswith('qsurf:'):
        _, dX, dZ = kind.split(':')
        return 'qsurf', 'qsurf_%dx%d' % (int(dX), int(dZ))
    raise ValueError('unknown catalyst kind %r' % kind)


def ensure_code(name):
    """Load a catalyst code, writing codes/qsurf_<dX>x<dZ>.json first if it does not exist yet."""
    try:
        return load_code(name)
    except KeyError:
        if not name.startswith('qsurf_'):
            raise
        import qsurf
        dX, dZ = (int(v) for v in name[len('qsurf_'):].split('x'))
        qsurf.write_code(dX, dZ)
        return load_code(name)


def _accepts_require_zero(circ):
    """Does the builder's rtdec take require_zero? (G2's MockCircuit does; E's core.ir after request 10.)"""
    import inspect
    try:
        return 'require_zero' in inspect.getsource(type(circ).rtdec)
    except (TypeError, OSError):
        return False


def _pairs(ctrl, targ):
    out = []
    for c, t in zip(ctrl, targ):
        out += [c, t]
    return out


class Catalyst:
    def __init__(self, circ, kind, mode, noise_kind='SD6', name='cat', set_catalyst=True, cat_prep_cycles=2,
                 prep_ps=True, correction_tick=True, max_attempts=50, noiseless_logical=False, confirm='auto',
                 abs_dets=False, anc_sets=1, steane_merge=False):
        # abs_dets (main session): qsurf cycle detectors and final-check detectors are the raw check values (ideal 0
        # after the gauge fix) instead of differences with the previous cycle, so a detector fires exactly when the
        # check deviates in that cycle (used by the time-like tolerant soft policy, post/softcat.py)
        # anc_sets=2 (main session, qsurf): two ancilla sets used in alternate cycles; the ancillas of a cycle are
        # reset in the measurement tick of the previous cycle, so a cycle has one measurement/reset tick (one
        # resonator idle under SI1000) and 5 ticks instead of 6
        self.abs_dets = bool(abs_dets)
        self.anc_sets = int(anc_sets)
        # steane_merge (main session 2026-10-06, Steane catalysts): couple both ancilla blocks first (D -> A, then
        # B -> D) and measure A and B in one tick, so a round has one measurement tick (one resonator idle under
        # SI1000) and 3 ticks instead of 4.  B's X errors reach the data after the D -> A coupling either way.
        self.steane_merge = bool(steane_merge)
        assert self.anc_sets in (1, 2)
        assert self.anc_sets == 1 or mode == 'detect', 'anc_sets=2 is for detect mode (no real-time decoding)'
        assert mode in ('correct', 'detect'), mode
        assert noise_kind in ('SD6', 'SI1000'), noise_kind
        assert confirm in ('auto', 'repeat', 'expr', 'none'), confirm
        if confirm == 'auto':
            confirm = 'repeat' if _accepts_require_zero(circ) else 'expr'
        self.c = circ
        self.kind, self.mode, self.noise_kind, self.name = kind, mode, noise_kind, name
        self.family, codename = parse_kind(kind)
        self.code = ensure_code(codename)
        self.HX, self.HZ, self.xL, self.zL = arrays(self.code)
        self.n = n = int(self.code['n'])
        self.cat_prep_cycles = int(cat_prep_cycles)
        self.prep_ps = bool(prep_ps)
        self.correction_tick = bool(correction_tick)
        self.max_attempts = int(max_attempts)
        self.noiseless_logical = bool(noiseless_logical)
        self.confirm = confirm
        self.lutX = build_lut(self.code, 'X')       # X corrections from the Z-check syndrome H_Z a
        self.lutZ = build_lut(self.code, 'Z')       # Z corrections from the X-check syndrome H_X b
        self.data = [circ.qutrit('%s.d%d' % (name, j)) for j in range(n)]
        if self.family == 'steane':
            self.A_out = [circ.qutrit('%s.A%d' % (name, j)) for j in range(n)]
            self.B_out = [circ.qutrit('%s.B%d' % (name, j)) for j in range(n)]
            self.A_scr = [circ.qutrit('%s.Afac%d' % (name, j)) for j in range(3 * n)]
            self.B_scr = [circ.qutrit('%s.Bfac%d' % (name, j)) for j in range(3 * n)]
            self.fac = {'plus': Factory(self.code, 'plus'), 'zero': Factory(self.code, 'zero')}
        else:
            geo = self.code['geometry']
            self.checks = geo['checks']
            self.anc = [circ.qutrit('%s.a%s%d' % (name, ch['type'], ci)) for ci, ch in enumerate(self.checks)]
            self.anc_list = [self.anc]
            if self.anc_sets == 2:
                self.anc_list.append([circ.qutrit('%s.b%s%d' % (name, ch['type'], ci))
                                      for ci, ch in enumerate(self.checks)])
            self.cur_set = 0
            self.last_mtick = None
            self.sync_reset = None    # R10A cat_sync: reset tick of the next cycle's ancillas (outer round reset tick)
            # check index of every H_X / H_Z row
            self.xrow = {ch['row']: ci for ci, ch in enumerate(self.checks) if ch['type'] == 'X'}
            self.zrow = {ch['row']: ci for ci, ch in enumerate(self.checks) if ch['type'] == 'Z'}
            self.ref = {ci: None for ci in range(len(self.checks))}   # reference record of each check
        if set_catalyst:
            circ.set_catalyst(self.code, self.data, init='plus')
        self.ncycle = 0
        self.nfactory = {'plus': 0, 'zero': 0}
        self.factory_log = []     # (tick, 'plus'|'zero') of every offline factory, in creation order
        self.layout = []          # (gadget, tick0, tick_end, {tick: description})
        self.final = None
        self.prepared = False
        self._one = None          # constant-1 record for confirm='expr'

    # ------------------------------------------------------------------------------ helpers
    def _tags(self, sector, stage, ps):
        tags = ['CAT', sector, stage]
        if ps:
            tags.insert(0, 'PS')
        return tuple(tags)

    def _det(self, terms, sector, stage, ps):
        terms = [(int(c) % 3, r) for c, r in terms if int(c) % 3]
        if not terms:
            return None
        return self.c.detector(terms, kind='T', tags=self._tags(sector, stage, ps))

    def _factory(self, tick, kind, out, scratch):
        """Offline verified-ancilla factory (thresh Sec. 6); output block `out` alive at `tick`."""
        f = self.fac[kind]
        n = self.n
        loc = list(out) + list(scratch)          # local qutrit b*n + j -> id
        blk = self.c.offline_block(tick, max_attempts=self.max_attempts)
        recs = []
        for lt, tk in enumerate(f.ticks):
            byname = {}
            for g, tg in tk:
                byname.setdefault(g, []).extend(tg)
            for g, tg in byname.items():
                ids = [loc[q] for q in tg]
                r = blk.op(lt, g, ids)
                if g in ('TM', 'TMX'):
                    recs += list(zip(tg, r))
        # local record numbering in Factory follows tick order then target order; rebuild the map
        recmap = {}
        k = 0
        for lt, tk in enumerate(f.ticks):
            for g, tg in tk:
                if g in ('TM', 'TMX'):
                    recmap[k] = tg[0]
                    k += 1
        byq = dict(recs)
        for form in f.accept:
            blk.accept([(c, byq[recmap[r]]) for c, r in form])
        self.nfactory[kind] += 1
        self.factory_log.append((int(tick), kind))
        return blk

    def _logical_tick(self, tick, vec, gate_pos, gate_neg, others_ti):
        """One tick of ideal Pauli gates X(vec) or Z(vec) on the data (exponent 1 -> gate_pos, 2 -> gate_neg;
        the engine applies them to Q) and, if others_ti, one-qutrit gate slots TI on the remaining data."""
        nl = self.noiseless_logical
        pos = [self.data[j] for j in range(self.n) if vec[j] == 1]
        neg = [self.data[j] for j in range(self.n) if vec[j] == 2]
        if pos:
            self.c.op(tick, gate_pos, pos, noiseless=nl)
        if neg:
            self.c.op(tick, gate_neg, neg, noiseless=nl)
        if others_ti:
            rest = [self.data[j] for j in range(self.n) if vec[j] == 0]
            if rest:
                self.c.op(tick, 'TI', rest)

    def _const_one(self, tick):
        """A record with value 1 in every shot: noiseless TR, TX, TM on a private qutrit at ticks tick..tick+2
        (TX on a non-catalyst qutrit is a frame operation, so the record is 0 + 1)."""
        if self._one is None:
            q = self.c.qutrit('%s.one' % self.name)
            self.c.op(tick, 'TR', [q], noiseless=True)
            self.c.op(tick + 1, 'TX', [q], noiseless=True)
            self._one = self.c.op(tick + 2, 'TM', [q], noiseless=True)[0]
        return self._one

    def _gated_digits(self, forms, deltas):
        """Syndrome digits s'_i = s_i if every delta_j = 0, else 0, in E's expression syntax:
        I_j = MODE(d_j, 2 d_j, ONE) is 1 iff d_j != 0; D = MODE(I_1..I_r, ONE x (r-1)) is their OR;
        s'_i = MODE(s_i, s_i, 2 D + ONE, D + 2 ONE) (ties go to the last tied value)."""
        one = self._one
        r = len(deltas)
        ind = [('MODE', [d, ('SUM', [(2, d)]), one]) for d in deltas]
        D = ('MODE', ind + [one] * (r - 1))
        t1 = ('SUM', [(2, D), (1, one)])
        t2 = ('SUM', [(1, D), (2, one)])
        return [('MODE', [f, f, t1, t2]) for f in forms]

    # ------------------------------------------------------------------------------ Steane
    def _steane_round(self, t0, stage):
        c, n = self.c, self.n
        if self.steane_merge:
            self._factory(t0, 'plus', self.A_out, self.A_scr)
            c.op(t0, 'TSUM', _pairs(self.data, self.A_out))                   # D -> A
            self._factory(t0 + 1, 'zero', self.B_out, self.B_scr)
            c.op(t0 + 1, 'TSUM', _pairs(self.B_out, self.data))               # B -> D
            recA = c.op(t0 + 2, 'TM', self.A_out, link=('CATBLOCK', 'Z'))
            recB = c.op(t0 + 2, 'TMX', self.B_out, link=('CATBLOCK', 'X'))
        else:
            self._factory(t0, 'plus', self.A_out, self.A_scr)
            c.op(t0, 'TSUM', _pairs(self.data, self.A_out))                   # D -> A
            recA = c.op(t0 + 1, 'TM', self.A_out, link=('CATBLOCK', 'Z'))
            self._factory(t0 + 2, 'zero', self.B_out, self.B_scr)
            c.op(t0 + 2, 'TSUM', _pairs(self.B_out, self.data))               # B -> D
            recB = c.op(t0 + 3, 'TMX', self.B_out, link=('CATBLOCK', 'X'))
        # data syndromes: s_x = H_Z m_A (X errors), s_z = -H_X m_B (Z errors), thresh steane README
        sx = [[(int(self.HZ[i, j]), recA[j]) for j in range(n) if self.HZ[i, j]] for i in range(self.HZ.shape[0])]
        sz = [[(int(-self.HX[i, j]) % 3, recB[j]) for j in range(n) if self.HX[i, j]]
              for i in range(self.HX.shape[0])]
        ps = self.mode == 'detect'
        for f in sx:
            self._det(f, 'ZS', stage, ps)
        for f in sz:
            self._det(f, 'XS', stage, ps)
        if self.steane_merge:
            lay = {t0: 'TSUM data->A (A from offline |+>_L factory)',
                   t0 + 1: 'TSUM B->data (B from offline |0>_L factory)',
                   t0 + 2: 'TM A and TMX B [data idle, measurement tick]'}
            tm = t0 + 2
        else:
            lay = {t0: 'TSUM data->A (A from offline |+>_L factory)', t0 + 1: 'TM A [data idle, measurement tick]',
                   t0 + 2: 'TSUM B->data (B from offline |0>_L factory)', t0 + 3: 'TMX B [data idle, measurement tick]'}
            tm = t0 + 3
        t = tm + 1
        if self.mode == 'correct':
            c.rtdec(tm, 'LUT3', table=self.lutX, syndrome=sx, targets=list(self.data))
            c.rtdec(tm, 'LUT3', table=self.lutZ, syndrome=sz, targets=list(self.data))
            if self.correction_tick:
                c.op(t, 'TI', self.data)
                lay[t] = 'TI on all data (correction tick; RTDEC LUT3 X and Z after tick %d)' % tm
                t += 1
        return t, lay

    # ------------------------------------------------------------------------------ qsurf
    def _qsurf_cycle(self, t0, data_reset=False, types=('X', 'Z')):
        """One syndrome cycle (6 ticks) of the checks of the given types (main session: types=('Z',) gives a
        Z-check-only cycle). Returns (tick_end, {check index: record handle})."""
        c = self.c
        sched = self.code['geometry']['schedule']['ticks']
        anc = self.anc_list[self.cur_set]
        zanc = [anc[ci] for ci, ch in enumerate(self.checks) if ch['type'] == 'Z' and 'Z' in types]
        xanc = [anc[ci] for ci, ch in enumerate(self.checks) if ch['type'] == 'X' and 'X' in types]
        early = self.anc_sets == 2 and self.last_mtick is not None and not data_reset
        tr = self.last_mtick if early else t0          # reset tick of this cycle's ancillas
        td = t0                                         # reset tick of the data (first preparation cycle)
        if getattr(self, 'sync_reset', None) is not None:
            # R10A cat_sync: the ancillas (and, in the first preparation cycle, the data) are reset in the reset tick
            # of the outer round this cycle runs beside
            if data_reset:
                assert self.sync_reset <= t0, (self.sync_reset, t0)
                td = self.sync_reset
            else:
                assert early and self.sync_reset < t0, (self.sync_reset, t0)
            tr = self.sync_reset
            self.sync_reset = None
        if data_reset:
            c.op(td, 'TRX', self.data)
        if zanc:
            c.op(tr, 'TR', zanc)
        if xanc:
            c.op(tr, 'TRX', xanc)
        tg = t0 if early else t0 + 1                     # first gate tick
        for k in range(4):
            s_pairs, si_pairs = [], []
            for e in sched[k]:
                if e['type'] not in types:
                    continue
                a, q = anc[e['check']], self.data[e['pos']]
                if e['type'] == 'Z':
                    (s_pairs if e['gate'] == 'TSUM' else si_pairs).extend([q, a])
                else:
                    s_pairs.extend([a, q])
            if s_pairs:
                c.op(tg + k, 'TSUM', s_pairs)
            if si_pairs:
                c.op(tg + k, 'TSUMI', si_pairs)
        gid = '%sc%d' % (self.name, self.ncycle)
        self.ncycle += 1
        recs = {}
        tm = tg + 4
        for ci, ch in enumerate(self.checks):
            if ch['type'] not in types:
                continue
            coeffs = {int(p): int(v) for p, v in zip(ch['support'], ch['coeffs'])}
            nm = 'TM' if ch['type'] == 'Z' else 'TMX'
            recs[ci] = c.op(tm, nm, [anc[ci]], link=('CAT', gid, ch['type'], coeffs))[0]
        if self.anc_sets == 2:
            self.last_mtick = tm
            self.cur_set ^= 1
        return tm + 1, recs

    def _qsurf_forms(self, recs):
        """Data-syndrome forms: s_x[i] = record of the Z check of H_Z row i; s_z[i] = -record of the X check
        of H_X row i (an X(h) check records -h.b)."""
        sx = [[(1, recs[self.zrow[i]])] for i in range(self.HZ.shape[0])]
        sz = [[(2, recs[self.xrow[i]])] for i in range(self.HX.shape[0])]
        return sx, sz

    # ------------------------------------------------------------------------------ public API
    def prepare(self, tick0):
        """Prepare |omega>_L = Z_L |+>_L on the data. Returns the first tick after the gadget."""
        c = self.c
        if self.family == 'steane':
            self._factory(tick0, 'plus', self.data, self.A_scr)
            self._logical_tick(tick0, self.zL, 'TZ', 'TZI', False)
            lay = {tick0: 'offline |+>_L factory with output = data, then TZ/TZI on supp(z_L) (Z_L)'}
            t, lay2 = self._steane_round(tick0 + 1, 'CPREP')
            lay.update(lay2)
        else:
            K = self.cat_prep_cycles
            assert K >= 1
            if self.mode == 'correct' and self.confirm == 'expr':
                self._const_one(tick0)
            t = tick0
            lay = {}
            prev = None
            sync = getattr(self, 'prep_sync', None)
            for k in range(K):
                if sync is not None and k > 0:
                    # R10A cat_sync: reset with outer prep round k, gates in its CX ticks, measure with it
                    Rk, Mk = sync[k]
                    assert self.anc_sets == 2 and Mk - 4 > Rk >= self.last_mtick, (Rk, Mk, self.last_mtick)
                    self.sync_reset = Rk
                    t = Mk - 4
                elif sync is not None and getattr(self, 'prep_mode', 'A') == 'B':
                    # R10A prep B: resets in outer round 0's reset tick, gates one tick later, measurement in the reset
                    # tick of outer round 1 (s7f's timing with its reset tick merged into tick 0)
                    R0, M0 = sync[0]
                    assert len(sync) > 1 and sync[1][0] == R0 + 6, sync
                    self.sync_reset = R0
                    t = R0 + 1
                elif sync is not None:
                    assert sync[0][1] == t + 5 and sync[0][0] == t, (sync, t)
                t1, recs = self._qsurf_cycle(t, data_reset=(k == 0))
                lay[t] = ('TRX data + ' if k == 0 else '') + 'reset ancillas [data idle if not reset]'
                for kk in range(4):
                    lay[t + 1 + kk] = 'cycle gate tick %d' % kk
                lay[t + 5] = 'TM/TMX ancillas, QLINK_CAT group [data idle, measurement tick]'
                for ci, ch in enumerate(self.checks):
                    sector = 'ZS' if ch['type'] == 'Z' else 'XS'
                    if prev is None:
                        if ch['type'] == 'X':            # X checks of |+>^n are deterministic
                            self._det([(1, recs[ci])], sector, 'CPREP', self.prep_ps)
                    else:
                        self._det([(1, recs[ci]), (2, prev[ci])], sector, 'CPREP', self.prep_ps)
                prev = recs
                t = t1
            sx, _ = self._qsurf_forms(prev)
            c.rtdec(t - 1, 'LUT3', table=self.lutX, syndrome=sx, targets=list(self.data))   # gauge fix
            self._logical_tick(t, self.zL, 'TZ', 'TZI', True)
            lay[t] = 'TZ/TZI on supp(z_L) (Z_L) and TI on the other data (gauge-fix X gates)'
            t += 1
            for ci, ch in enumerate(self.checks):
                self.ref[ci] = prev[ci] if ch['type'] == 'X' else None   # Z syndrome zeroed by the gauge fix
        self.layout.append(('prepare', tick0, t, lay))
        self.prepared = True
        return t

    def ec_round(self, tick0, stage='PASS', types=('X', 'Z')):
        """One R_c. Returns the first tick after the gadget. types (qsurf, detect mode only): the check types
        measured in this cycle, ('Z',) for a Z-check-only confirmation cycle."""
        if self.family == 'steane':
            t, lay = self._steane_round(tick0, stage)
        else:
            if tuple(sorted(types)) != ('X', 'Z'):
                assert self.mode == 'detect', 'partial cycles are for detect mode only'
            t, recs = self._qsurf_cycle(tick0, types=types)
            lay = {tick0: 'reset ancillas [data idle, reset tick]'}
            for kk in range(4):
                lay[tick0 + 1 + kk] = 'cycle gate tick %d' % kk
            lay[tick0 + 5] = 'TM/TMX ancillas, QLINK_CAT group [data idle, measurement tick]'
            ps = self.mode == 'detect'
            # detectors: difference with the previous cycle (raw record where the reference is zero, i.e.
            # the Z checks right after the gauge fix of the preparation)
            for ci, ch in enumerate(self.checks):
                if ci not in recs:
                    continue
                sector = 'ZS' if ch['type'] == 'Z' else 'XS'
                terms = [(1, recs[ci])]
                if self.ref[ci] is not None and not self.abs_dets:
                    terms.append((2, self.ref[ci]))
                self._det(terms, sector, stage, ps)
            if self.mode == 'correct':
                # repeat-confirmed lookup: correct with LUT[s_k] only if s_k = s_{k-1} in that sector
                sx, sz = self._qsurf_forms(recs)
                for sector, forms, table, rows in (('Z', sx, self.lutX, self.zrow), ('X', sz, self.lutZ, self.xrow)):
                    cis = [rows[i] for i in range(len(rows))]
                    if self.confirm == 'none':
                        self.c.rtdec(tick0 + 5, 'LUT3', table=table, syndrome=forms, targets=list(self.data))
                        continue
                    if any(self.ref[ci] is None for ci in cis):
                        continue        # reference zero (just after the gauge fix): LUT[s] only if s = 0, a no-op
                    req = [[(1, recs[ci]), (2, self.ref[ci])] for ci in cis]
                    if self.confirm == 'repeat':
                        self.c.rtdec(tick0 + 5, 'LUT3', table=table, syndrome=forms, targets=list(self.data),
                                     require_zero=req)
                    else:
                        self.c.rtdec(tick0 + 5, 'LUT3', table=table, syndrome=self._gated_digits(forms, req),
                                     targets=list(self.data))
                if self.correction_tick:
                    self.c.op(t, 'TI', self.data)
                    lay[t] = 'TI on all data (correction tick; RTDEC LUT3 X and Z after tick %d)' % (tick0 + 5)
                    t += 1
            for ci in self.ref:
                if ci in recs:
                    self.ref[ci] = recs[ci]
        self.layout.append(('ec_round', tick0, t, lay))
        return t

    def shift(self, tick0):
        """Physical X_L: TX (exponent 1) / TXI (exponent 2) on supp(x_L), one tick."""
        self._logical_tick(tick0, self.xL, 'TX', 'TXI', False)
        self.layout.append(('shift', tick0, tick0 + 1, {tick0: 'TX/TXI on supp(x_L) [other data idle]'}))
        return tick0 + 1

    def final_check(self, tick0, stage='FINAL'):
        """TMX on all data in code order with QLINK_FINAL. Returns tick0 + 1."""
        c, n = self.c, self.n
        recF = c.op(tick0, 'TMX', self.data, link=('FINAL',))
        ps = self.mode == 'detect'
        dets = []
        for i in range(self.HX.shape[0]):
            terms = [(int(self.HX[i, j]), recF[j]) for j in range(n) if self.HX[i, j]]
            if self.family == 'qsurf' and not self.abs_dets:
                ref = self.ref[self.xrow[i]]
                if ref is not None:
                    terms.append((1, ref))           # ancilla record -h.b plus h.m = 0
            dets.append(self._det(terms, 'XS', stage, ps))
        self.final = dict(records=recF, detectors=dets)
        self.layout.append(('final_check', tick0, tick0 + 1, {tick0: 'TMX on all data, QLINK_FINAL [measurement tick]'}))
        meta = self.final_info()
        try:
            self.c.meta.setdefault('catalyst', {}).update(meta)
        except AttributeError:
            pass
        return tick0 + 1

    # ------------------------------------------------------------------------------ post-processing
    def final_info(self):
        """JSON-able description of the final check for post-processing."""
        return dict(kind=self.kind, code=self.code['name'], code_path=self.code.get('_path'), mode=self.mode,
                    n=self.n, xL=self.xL.tolist(), HX=self.HX.tolist(), lut_Z=self.lutZ,
                    rule=('lambda = x_L . m mod 3, accept iff lambda = 1 (detect mode: H_X m = 0 enforced by the '
                          'PS detectors)' if self.mode == 'detect' else
                          'c = LUT_Z[H_X m] (add), lambda = x_L . (m + c) mod 3, accept iff lambda = 1'),
                    final_detectors=[d for d in (self.final or {}).get('detectors', []) if d is not None])

    def decode_final(self, m):
        """lambda from the final record string m (code order), or from a 2D array of strings (one per row).
        Returns (lambda, syndrome_zero) as ints/bools, or as arrays for 2D input."""
        M = np.array(m, dtype=np.int64) % 3
        one = M.ndim == 1
        M = M.reshape(-1, self.n)
        S = (M @ self.HX.T) % 3
        if self.mode == 'correct':
            if getattr(self, '_lutZ_obj', None) is None:
                self._lutZ_obj = LUT(self.lutZ)
            M = (M + self._lutZ_obj.corrections(S)) % 3
        lam = (M @ self.xL) % 3
        s0 = ~S.any(axis=1)
        if one:
            return int(lam[0]), bool(s0[0])
        return lam, s0

    def groups(self, m, seed=0):
        """m groups of catalyst positions for 'seq:m' control (none contains a logical support)."""
        return propose_groups(self.code, m, seed=seed)

    def compiled_ticks(self, noise_kind=None):
        """Compiled tick count of each gadget under E's writer (needs core.ir): builds a throwaway circuit with
        the same options and returns {'prepare', 'ec_round', 'shift', 'final_check': ticks}."""
        import tempfile
        sys.path.insert(0, ROOT)
        from core.ir import Circuit, NoiseModel
        nk = noise_kind or self.noise_kind
        cc = Circuit()
        cat = Catalyst(cc, self.kind, self.mode, nk, name='tmp', cat_prep_cycles=self.cat_prep_cycles,
                       prep_ps=self.prep_ps, correction_tick=self.correction_tick, confirm=self.confirm,
                       steane_merge=self.steane_merge)
        q = cc.qubit('dummy')
        cc.set_branches(1)
        cc.branch_qubit(0, q)
        cc.set_outer(dict(data_ids=[q]))
        cc.op(0, 'R', [q], noiseless=True)
        t = cat.prepare(0)
        t = cat.ec_round(t)
        t = cat.shift(t)
        cat.final_check(t)
        with tempfile.TemporaryDirectory() as d:
            meta = cc.write(os.path.join(d, 'x.pir'), NoiseModel(nk, 1e-3))
        orig = meta['tick_orig']
        out = {}
        for gname, t0, t1, lay in cat.layout:
            out[gname] = sum(1 for o in orig if t0 <= o < t1)
        return out

    def resources(self):
        n = self.n
        out = dict(kind=self.kind, code=self.code['name'], mode=self.mode, n_data=n)
        corr = 1 if (self.mode == 'correct' and self.correction_tick) else 0
        if self.family == 'steane':
            fp, fz = self.fac['plus'], self.fac['zero']
            out.update(
                ec_ancilla_blocks=2, ec_ancilla_qutrits=2 * n,
                factory_qutrits_each=4 * n,
                qutrits_in_circuit=9 * n,
                qutrits_physical_min=n + 8 * n,
                factory_ticks={'plus': fp.depth, 'zero': fz.depth},
                factory_twoq_gates={'plus': fp.n_twoq, 'zero': fz.n_twoq},
                factory_runs_built=dict(self.nfactory),
                factory_max_attempts=self.max_attempts,
                ticks_per_round=4 + corr,
                data_ticks_per_round=dict(twoq=2, measurement_idle=2, correction=corr),
                prepare_ticks=1 + 4 + corr,
                note=('qutrits_in_circuit: data, A and B output blocks, 3n scratch per factory type (the '
                      'preparation factory reuses the A scratch). A pipelined machine needs about '
                      'ceil(factory_ticks / (acceptance * ticks_per_round)) factories of each type to deliver '
                      'one A and one B block per round; acceptance comes from the engine counters.'))
        else:
            r = len(self.checks)
            one = 1 if (self.mode == 'correct' and self.confirm == 'expr') else 0
            r = r * self.anc_sets
            out.update(
                ancilla_qutrits=r, qutrits_in_circuit=n + r + one, qutrits_physical_min=n + r,
                constant_qutrit=bool(one),
                factory_qutrits_each=0, ticks_per_cycle=6, ticks_per_round=6 + corr,
                prepare_ticks=6 * self.cat_prep_cycles + 1, cat_prep_cycles=self.cat_prep_cycles,
                data_ticks_per_round=dict(twoq=4, reset_idle=1, measurement_idle=1, correction=corr))
        out['shift_ticks'] = 1
        out['final_check_ticks'] = 1
        return out
