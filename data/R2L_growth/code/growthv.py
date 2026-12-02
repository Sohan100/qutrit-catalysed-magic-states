"""Growth variants for set 3 (agent R2L_growth, decoder study round 2).

A generalization of c25/growth3/src/growth.py (agent G3) with the same interface (prep, body0, dets, sref, mpp_block,
sampling_circuit, standalone_circuit, resources, zbar_big, xbar_big, s_local, nq_local, R0, C0, c0, D), so that the
joint decoders of c25/growth3 (interface.py, joint.py, xsplit.py) and A's ZSplitT run on it unchanged.

Options (defaults reproduce growth.Growth exactly):
  place      'corner' (S at rows 0..R0-1, cols 0..C0-1) or 'center' (S in the middle of the D x D code)
  init       basis of the new data at each stage: 'base' (right of the old code within its rows |+>, the rest |0>),
             'cornerX' (every new column |+>, below the old code within its columns |0>),
             'diag' (corner block split on its diagonal: |+> above it, |0> on and below it)
  pre_rounds noisy rounds of the R0 x C0 code alone before the growth starts
  steps      intermediate sizes [(Dk, rounds_k), ...] before the final D (two-step growth)
  rounds     noisy rounds of the final code; then an ideal readout (noiseless MPP of every check)
  seam_first True: in the first round of each stage, the CX slots of the checks that have no first-round detector
             (random first value) come first (no effect on the order inside each check)

Detectors: a check of a new stage whose old part is one check of the previous code (same type) and whose new data are
all in its basis compares with that check's last record ('old' / 'merged'; a check of S compares with the pass's last
noisy record through ref when no S round precedes it), a check with no old part and new data all in its basis gets an
absolute detector ('new'), every other first-round check has none.  The first round after the pass is round 0 (a pre
round if pre_rounds > 0); dets[j]['stage'] gives the stage (0 = pre rounds, 1.. = growth stages).
"""
import os
import sys

import numpy as np
import stim

G3SRC = os.environ.get('G3SRC') or next(p for p in ('@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src',
                                                    '@QCAT_ROOT@/root/tmp/claude-0/scratch/c25/growth3/src') if os.path.isdir(p))
if G3SRC not in sys.path:
    sys.path.insert(0, G3SRC)
import common as C  # noqa: E402
from core.ir import Circuit, NoiseModel  # noqa: E402
from gadgets import outer as O  # noqa: E402

QOPS = {'R', 'RX', 'H', 'X', 'Z', 'CX', 'CZ', 'M', 'MX'}


def _layout(R, Cc, ro, co):
    """plaquettes of an R x C rotated code placed at offset (ro, co), in global coordinates (i, j, type, supp)"""
    data, plaqs = O.surface_layout(R, Cc)
    out = []
    for pl in plaqs:
        out.append(dict(i=pl['i'] + ro, j=pl['j'] + co, type=pl['type'],
                        supp=[(r + ro, c + co) for r, c in pl['supp']]))
    dat = {(r + ro, c + co) for (r, c) in data}
    return dat, out


class GrowthV:
    def __init__(self, R0, C0, D, rounds, noise, p, c0=None, workdir=None, zero_noise=False, place='corner',
                 init='base', pre_rounds=0, steps=(), seam_first=False, tag=None, mirror=False):
        assert R0 <= D and C0 <= D
        self.R0, self.C0, self.D, self.rounds, self.noise, self.p = R0, C0, D, rounds, noise, p
        self.c0 = C0 // 2 if c0 is None else c0
        self.zero_noise = zero_noise
        self.place, self.init, self.pre_rounds, self.steps, self.seam_first = place, init, pre_rounds, list(steps), seam_first
        # mirror: Z checks in the up-down mirrored order (SW, SE, NW, NE), X checks in the left-right mirrored order
        # (NE, SE, NW, SW) in every round of the growth; hooks keep their orientation, the backward-in-time diagonal
        # edges of the decoding graph point up-right (X errors) and down-right... see report
        self.mirror = mirror
        # mirror=True: both CX orders rotated by 180 degrees (Z: SE, SW, NE, NW; X: SE, NE, SW, NW), the same spatial
        # map for both check types so the simultaneous X and Z checks stay compatible; hooks keep their orientation
        self.order_z = [(1, 1), (1, 0), (0, 1), (0, 0)] if mirror else O.ORDER_Z
        self.order_x = [(1, 1), (0, 1), (1, 0), (0, 0)] if mirror else O.ORDER_X
        if place == 'corner':
            self.ro, self.co = 0, 0
        elif place == 'center':
            self.ro, self.co = (D - R0) // 2, (D - C0) // 2
            assert (self.ro + self.co) % 2 == 0, 'checkerboard parity'
        elif place.startswith('off'):
            k = int(place[3:])
            self.ro, self.co = k, k                # S k rows below the top boundary, k columns right of the left one
        else:
            raise ValueError(place)
        workdir = workdir or os.path.join(C.G3, 'circ')
        os.makedirs(workdir, exist_ok=True)
        self.tag = tag or ('v_%s_%s_pre%d_st%s_sf%d%s' % (place, init, pre_rounds,
                                                         '-'.join('x'.join(str(v) for v in s) for s in self.steps) or 'none',
                                                         int(seam_first), '_mir' if mirror else ''))
        self.path = os.path.join(workdir, 'grow_%dx%d_D%d_r%d_%s_%g_%s%s.pir' % (
            R0, C0, D, rounds, noise, p, self.tag, '_nonoise' if zero_noise else ''))
        self._build_pir()
        self._to_stim()

    # ------------------------------------------------------------------ geometry of the stages
    def _stage_geoms(self):
        """[(name, R, C, ro, co, rounds)] stage 0 = S (pre rounds), then the growth stages"""
        R0, C0, D = self.R0, self.C0, self.D
        g = [('S', R0, C0, self.ro, self.co, self.pre_rounds)]
        for st in self.steps + [(D, self.rounds)]:
            if len(st) == 2:
                Rk, Ck, rk = st[0], st[0], st[1]
            else:
                Rk, Ck, rk = st
            if self.place == 'corner' or self.place.startswith('off'):
                g.append(('R%dC%d' % (Rk, Ck), Rk, Ck, 0, 0, rk))
            else:
                g.append(('R%dC%d' % (Rk, Ck), Rk, Ck, (D - Rk) // 2, (D - Ck) // 2, rk))
        return g

    def _basis(self, rc, old_rows, old_cols):
        """basis of a new data qubit rc given the row/col ranges [r0, r1), [c0, c1) of the previous code"""
        r, c = rc
        (r0, r1), (c0, c1) = old_rows, old_cols
        inrows = r0 <= r < r1
        incols = c0 <= c < c1
        if self.init == 'base':
            # right (or left) of the old code within its rows: |+>; everything else (above, below, corners): |0>
            return 'X' if inrows and not incols else 'Z'
        if self.init == 'cornerX':
            return 'Z' if incols and not inrows else 'X'
        if self.init == 'diag':
            if inrows and not incols:
                return 'X'
            if incols and not inrows:
                return 'Z'
            # corner block: distance from the old code's corner
            dr = (r - r1) if r >= r1 else (r0 - 1 - r)
            dc = (c - c1) if c >= c1 else (c0 - 1 - c)
            return 'X' if dc > dr else 'Z'
        raise ValueError(self.init)

    # ------------------------------------------------------------------ PIR (ops and noise)
    def _build_pir(self):
        R0, C0, D = self.R0, self.C0, self.D
        c = Circuit()
        big_data, big_plaqs = O.surface_layout(D, D)
        geoms = self._stage_geoms()
        stage_codes = [_layout(R, Cc, ro, co) for (_, R, Cc, ro, co, _) in geoms]
        sS = stage_codes[0][0]
        order = [(r + self.ro, cc + self.co) for r in range(R0) for cc in range(C0)]
        order += [rc for rc in sorted(big_data) if rc not in sS]
        q = {rc: c.qubit('d%d_%d' % rc) for rc in order}
        self.q = q
        self.s_local = [q[(r + self.ro, cc + self.co)] for r in range(R0) for cc in range(C0)]
        assert self.s_local == list(range(R0 * C0))
        # ancillas: one per plaquette position (i, j) used by any stage
        anc = {}
        for pl in big_plaqs:                       # the final code's ancillas first (growth.py numbering)
            anc[(pl['i'], pl['j'])] = c.qubit('ba%d' % len(anc))
        for dat, pls in stage_codes:
            for pl in pls:
                key = (pl['i'], pl['j'])
                if key not in anc:
                    anc[key] = c.qubit('bx%d_%d' % key)
        t = 0
        c.op(t, 'R', self.s_local, noiseless=True)
        c.noiseless_tick(t)
        t = 1
        self.basis = {}
        stage_recs = []           # per stage: list over rounds of {(type, i, j): rec handle}
        prev_rows, prev_cols = (self.ro, self.ro + R0), (self.co, self.co + C0)
        live = set(sS)
        for k, ((name, R, Cc, ro, co, rk), (dat, pls)) in enumerate(zip(geoms, stage_codes)):
            if rk == 0:
                stage_recs.append([])
                continue
            if k > 0:
                new = sorted(dat - live)
                for rc in new:
                    self.basis[rc] = self._basis(rc, prev_rows, prev_cols)
                nx = [q[rc] for rc in new if self.basis[rc] == 'X']
                nz = [q[rc] for rc in new if self.basis[rc] == 'Z']
                if nx:
                    c.op(t, 'RX', nx)
                if nz:
                    c.op(t, 'R', nz)
                live |= set(new)
                t += 1
            zp = [pl for pl in pls if pl['type'] == 'Z']
            xp = [pl for pl in pls if pl['type'] == 'X']
            oz = self.order_z if k > 0 else O.ORDER_Z
            ox = self.order_x if k > 0 else O.ORDER_X
            zcb = [(anc[(pl['i'], pl['j'])], [(kk + 1, q[(pl['i'] + a, pl['j'] + b)]) for kk, (a, b) in enumerate(oz)
                                              if (pl['i'] + a, pl['j'] + b) in dat]) for pl in zp]
            xcb = [(anc[(pl['i'], pl['j'])], [(kk + 1, q[(pl['i'] + a, pl['j'] + b)]) for kk, (a, b) in enumerate(ox)
                                              if (pl['i'] + a, pl['j'] + b) in dat], None) for pl in xp]
            recs = []
            for rnd in range(rk):
                zr, xr, t = O.emit_round(c, t, zchecks=zcb, xchecks=xcb, nslots=4, x_links=False)
                rr = {}
                for pl, h in zip(zp, zr):
                    rr[('Z', pl['i'], pl['j'])] = h
                for pl, h in zip(xp, xr):
                    rr[('X', pl['i'], pl['j'])] = h
                recs.append(rr)
            stage_recs.append(recs)
            prev_rows, prev_cols = (ro, ro + R), (co, co + Cc)
        allq = [q[rc] for rc in sorted(big_data)]
        c.op(t, 'M', allq, noiseless=True)          # liveness only; replaced by MPP in stim
        c.noiseless_tick(t)
        self.t_final = t
        nm = NoiseModel(self.noise, self.p, merge_1q=(self.noise == 'SI1000'))
        self.write_meta = c.write(self.path, nm)
        self.nq_local = c.nq
        self.big_data = big_data
        self.geoms, self.stage_codes = geoms, stage_codes
        self.stage_recs = [[{key: h.index for key, h in rr.items()} for rr in recs] for recs in stage_recs]
        # S checks: (type, sorted global S support) -> index in the pass's HZ / HX row order
        s_data, s_plaqs = O.surface_layout(R0, C0)
        self.sref = {}
        za = xa = 0
        for pl in s_plaqs:
            key = (pl['type'], tuple(sorted((r + self.ro, cc + self.co) for r, cc in pl['supp'])))
            if pl['type'] == 'Z':
                self.sref[key] = za
                za += 1
            else:
                self.sref[key] = xa
                xa += 1
        self.zplaq = [pl for pl in big_plaqs if pl['type'] == 'Z']
        self.xplaq = [pl for pl in big_plaqs if pl['type'] == 'X']
        if self.seam_first:
            raise NotImplementedError('seam_first')

    # ------------------------------------------------------------------ stim
    def _to_stim(self):
        prep = stim.Circuit()
        body = stim.Circuit()
        tick = -1
        nrec = 0
        last_tick_ops = []
        for line in open(self.path):
            f = line.split()
            if not f or f[0].startswith('#'):
                continue
            op = f[0]
            if op == 'TICK':
                tick += 1
                if tick >= 1:
                    body.append('TICK')
                continue
            if op in ('PIR', 'QUBITS', 'QUTRITS', 'BRANCHES', 'BRANCHQ', 'OUTER', 'OUTERDATA', 'XBAR', 'ZBAR'):
                continue
            tgt = prep if tick == 0 else body
            if op in QOPS:
                tg = [int(x) for x in f[1:]]
                if tick == self.write_meta['ntick'] - 1:
                    last_tick_ops.append((op, tg))
                    continue
                tgt.append(op, tg)
                if op in ('M', 'MX'):
                    assert tick > 0
                    nrec += len(tg)
                continue
            if op == 'I':
                continue
            if self.zero_noise and op in ('QDEP1', 'QDEP2', 'QXERR', 'QZERR'):
                continue
            if op == 'QDEP1':
                tgt.append('DEPOLARIZE1', [int(x) for x in f[2:]], float(f[1]))
            elif op == 'QDEP2':
                tgt.append('DEPOLARIZE2', [int(x) for x in f[2:]], float(f[1]))
            elif op == 'QXERR':
                tgt.append('X_ERROR', [int(x) for x in f[2:]], float(f[1]))
            elif op == 'QZERR':
                tgt.append('Z_ERROR', [int(x) for x in f[2:]], float(f[1]))
            else:
                raise ValueError('unexpected PIR line %r' % line.strip())
        assert len(last_tick_ops) == 1 and last_tick_ops[0][0] == 'M'
        assert len(prep) == 1 and prep[0].name == 'R', prep
        self.prep, self.body0 = prep, body
        self.nrec_body = nrec
        self._detectors()

    def _detectors(self):
        D_ = self.D
        dets = []
        big_index = {('Z', pl['i'], pl['j']): a for a, pl in enumerate(self.zplaq)}
        big_index.update({('X', pl['i'], pl['j']): a for a, pl in enumerate(self.xplaq)})
        geoms, codes, srecs = self.geoms, self.stage_codes, self.stage_recs
        # last records per (type, i, j) of the previous stage, and the support of its checks
        prev = None            # dict (type, sorted supp) -> (type, i, j) of the previous stage's check, and its last rec
        prev_last = None
        prev_data = None
        rnd_global = 0
        for k, ((name, R, Cc, ro, co, rk), (dat, pls), recs) in enumerate(zip(geoms, codes, srecs)):
            if rk == 0:
                continue
            bykey = {(pl['type'], pl['i'], pl['j']): pl for pl in pls}
            for r in range(rk):
                for (typ, i, j), rec in recs[r].items():
                    pl = bykey[(typ, i, j)]
                    sector = 'X' if typ == 'Z' else 'Z'
                    chk = big_index.get((typ, i, j))
                    base = dict(sector=sector, round=rnd_global + r, stage=k, typ=typ, pos=(i, j),
                                check=chk if chk is not None else -1)
                    if r > 0:
                        dets.append(dict(base, kind='bulk', recs=[rec, recs[r - 1][(typ, i, j)]], ref=None))
                        continue
                    supp = [tuple(x) for x in pl['supp']]
                    if prev is None:
                        # first measured stage after the pass: compare S checks with the pass's last record
                        sp = sorted(x for x in supp if x in codes[0][0])
                        npart = [x for x in supp if x not in codes[0][0]]
                        okN = all(self.basis.get(x) == typ for x in npart)
                        if not okN:
                            continue
                        if not sp:
                            dets.append(dict(base, kind='new', recs=[rec], ref=None))
                            continue
                        key = (typ, tuple(sp))
                        if key in self.sref:
                            dets.append(dict(base, kind='old' if not npart else 'merged', recs=[rec],
                                             ref=(typ, self.sref[key])))
                        continue
                    sp = sorted(x for x in supp if x in prev_data)
                    npart = [x for x in supp if x not in prev_data]
                    okN = all(self.basis.get(x) == typ for x in npart)
                    if not okN:
                        continue
                    if not sp:
                        dets.append(dict(base, kind='new', recs=[rec], ref=None))
                        continue
                    key = (typ, tuple(sp))
                    if key in prev:
                        dets.append(dict(base, kind='old' if not npart else 'merged', recs=[rec, prev_last[prev[key]]],
                                         ref=None))
            prev = {(pl['type'], tuple(sorted(tuple(x) for x in pl['supp']))): (pl['type'], pl['i'], pl['j']) for pl in pls}
            prev_last = recs[rk - 1]
            prev_data = dat
            rnd_global += rk
        # final: noiseless MPP of every check of the final code, compared with the last round
        last = srecs[-1][-1]
        for typ, plist in (('Z', self.zplaq), ('X', self.xplaq)):
            sector = 'X' if typ == 'Z' else 'Z'
            for a, pl in enumerate(plist):
                dets.append(dict(sector=sector, kind='final', round=rnd_global, stage=len(geoms), typ=typ,
                                 pos=(pl['i'], pl['j']), check=a, recs=[('mpp', typ, a), last[(typ, pl['i'], pl['j'])]],
                                 ref=None))
        # growth.py order: sector X (Z checks) then sector Z (X checks); rounds ascending; plaquette order of the stage
        # code (dict order of the round records = emit order); the final MPP detectors of the sector last
        def okey(j_d):
            j, d = j_d
            return (0 if d['sector'] == 'X' else 1, 1 if d['kind'] == 'final' else 0, d['round'], j)
        dets = [d for j, d in sorted(enumerate(dets), key=okey)]
        self.dets = dets
        self.mpp_index = {}
        k = 0
        for typ, plist in (('Z', self.zplaq), ('X', self.xplaq)):
            for a, pl in enumerate(plist):
                self.mpp_index[(typ, a)] = k
                k += 1
        self.n_mpp = k
        self.zbar_big = [self.q[(r, self.co + self.c0)] for r in range(D_)]
        self.xbar_big = [self.q[(self.ro, cc)] for cc in range(D_)]
        # the logicals must start as +1 eigenoperators: Zbar outside S on |0>, Xbar outside S on |+>
        for r in range(D_):
            rc = (r, self.co + self.c0)
            if rc in self.basis:
                assert self.basis[rc] == 'Z', ('Zbar on a non |0> qubit', rc)
        for cc in range(D_):
            rc = (self.ro, cc)
            if rc in self.basis:
                assert self.basis[rc] == 'X', ('Xbar on a non |+> qubit', rc)
        self.det_sector = np.array([d['sector'] for d in dets])
        self.det_ref = [d['ref'] for d in dets]

    # identical to growth.Growth from here on
    def mpp_block(self, qmap=None, types=('Z', 'X')):
        qm = (lambda x: x) if qmap is None else (lambda x: qmap[x])
        c = stim.Circuit()
        idx = {}
        k = 0
        for typ, plist in (('Z', self.zplaq), ('X', self.xplaq)):
            if typ not in types:
                continue
            for a, pl in enumerate(plist):
                tg = []
                for i, (r, cc) in enumerate(pl['supp']):
                    if i:
                        tg.append(stim.target_combiner())
                    qq = qm(self.q[(r, cc)])
                    tg.append(stim.target_z(qq) if typ == 'Z' else stim.target_x(qq))
                c.append('MPP', tg)
                idx[(typ, a)] = k
                k += 1
        return c, idx

    def _det_targets(self, d, nb, idx, ntot):
        tg = []
        for r in d['recs']:
            kk = (nb + idx[(r[1], r[2])]) if isinstance(r, tuple) else r
            tg.append(stim.target_rec(kk - ntot))
        return tg

    def sampling_circuit(self):
        c = self.body0.copy()
        mpp, idx = self.mpp_block()
        nb = self.nrec_body
        c += mpp
        ntot = nb + len(idx)
        for d in self.dets:
            c.append('DETECTOR', self._det_targets(d, nb, idx, ntot))
        c.append('OBSERVABLE_INCLUDE', [stim.target_z(x) for x in self.zbar_big], 0)
        c.append('OBSERVABLE_INCLUDE', [stim.target_x(x) for x in self.xbar_big], 1)
        return c

    def standalone_circuit(self, sector):
        c = stim.Circuit()
        c.append('R', self.s_local)
        if sector == 'Z':
            c.append('H', self.s_local)
        c += self.body0
        typ = 'Z' if sector == 'X' else 'X'
        mpp, idx = self.mpp_block(types=(typ,))
        nb = self.nrec_body
        c += mpp
        ntot = nb + len(idx)
        sel = [j for j, d in enumerate(self.dets) if d['sector'] == sector]
        for j in sel:
            c.append('DETECTOR', self._det_targets(self.dets[j], nb, idx, ntot))
        if sector == 'X':
            c.append('OBSERVABLE_INCLUDE', [stim.target_z(x) for x in self.zbar_big], 0)
        else:
            c.append('OBSERVABLE_INCLUDE', [stim.target_x(x) for x in self.xbar_big], 0)
        return c, sel

    def resources(self):
        wm = self.write_meta
        lc = wm['live_counts']
        ntick = wm['ntick']
        return dict(qubits=int(self.nq_local), data=self.D * self.D, ancillas=self.D * self.D - 1,
                    compiled_ticks=int(ntick - 2), rounds=self.rounds,
                    qubit_ticks=int(sum(x[0] for x in lc[1:ntick - 1])))
