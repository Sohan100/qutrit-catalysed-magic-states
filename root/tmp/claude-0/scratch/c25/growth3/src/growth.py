"""Growth of the pass's R0 x C0 rotated surface code into a D x D code (agent G3), as stim circuits under the pass's
noise model.

Geometry, schedule and noise are those of protocols/escape.py build_escape: the patch S sits at rows 0..R0-1,
columns 0..C0-1 of the D x D code (gadgets/outer.surface_layout plaquettes, N-shaped CX orders), new data right of S
start in |+>, new data below S in |0>, Zbar = Z on column c0, Xbar = X on row 0; one tick of new-data resets, then
``rounds`` noisy rounds of all D x D checks, then an ideal readout.  The circuit is written as a PIR by core/ir.py
with NoiseModel(noise, p, merge_1q=(noise == 'SI1000')) exactly as build_escape does (SI1000 compilation, idle and
resonator noise), and converted to stim op by op (QDEP1/QDEP2/QXERR/QZERR -> DEPOLARIZE1/DEPOLARIZE2/X_ERROR/Z_ERROR as
post/pir2stim.py).

Differences from build_escape, all outside the noisy part:
* S is not prepared by a noiseless product state and an ideal round.  Tick 0 holds a noiseless R on the S data only
  (it makes them live from the start, so they get the idle noise of the growth ticks), and the pass state enters as a
  Pauli frame injected after tick 0 (stim.FlipSimulator with stabilizer randomization off).  The growth's own first
  ops on S (H of the SI1000 CX compilation) therefore stay noisy; build_escape cancels some of them against the H of
  its noiseless preparation round.
* Detectors and observables are added in stim, for both sectors at once.  A first-round detector of a D x D check
  whose S part is an S check (the old checks and the bottom/right boundary checks of S merged with new |0>/|+> data)
  compares with that S check's previous record: in the joint decoding circuit the last noisy record of the pass
  (mirror record), in the sampled data m_last(s) = D_final(s) xor synd_s(fx, fz) xor-ed into the detector.  Checks
  with no S part and new data in their own basis get an absolute first detector, the others (random first value) none.
* The ideal readout is a noiseless MPP of every check plus Pauli-target observables (obs 0 = Zbar, obs 1 = Xbar),
  equivalent to build_escape's noiseless data measurement for each sector.

    G = Growth(7, 7, 15, 5, 'SI1000', 1e-3)
    G.prep, G.body                 # stim circuits on local qubit ids (S data first, row major)
    G.dets                         # list of dict(sector, kind, round, check, recs (body record indices), ref)
"""
import os
import sys

import numpy as np
import stim

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import common as C  # noqa: E402
from core.ir import Circuit, NoiseModel  # noqa: E402
from gadgets import outer as O  # noqa: E402

QOPS = {'R', 'RX', 'H', 'X', 'Z', 'CX', 'CZ', 'M', 'MX'}


class Growth:
    def __init__(self, R0, C0, D, rounds, noise, p, c0=None, workdir=None, zero_noise=False):
        assert R0 <= D and C0 <= D
        self.R0, self.C0, self.D, self.rounds, self.noise, self.p = R0, C0, D, rounds, noise, p
        self.c0 = C0 // 2 if c0 is None else c0
        self.zero_noise = zero_noise
        workdir = workdir or os.path.join(C.G3, 'circ')
        os.makedirs(workdir, exist_ok=True)
        self.path = os.path.join(workdir, 'grow_%dx%d_D%d_r%d_%s_%g%s.pir' % (R0, C0, D, rounds, noise, p,
                                                                          '_nonoise' if zero_noise else ''))
        self._build_pir()
        self._to_stim()

    # ------------------------------------------------------------------ PIR (ops and noise)
    def _build_pir(self):
        R0, C0, D = self.R0, self.C0, self.D
        c = Circuit()
        big_data, big_plaqs = O.surface_layout(D, D)
        s_data, s_plaqs = O.surface_layout(R0, C0)
        inS = lambda rc: rc[0] < R0 and rc[1] < C0           # noqa: E731
        right = lambda rc: rc[0] < R0 and rc[1] >= C0         # noqa: E731
        below = lambda rc: rc[0] >= R0                        # noqa: E731
        order = [rc for rc in sorted(big_data) if inS(rc)] + [rc for rc in sorted(big_data) if not inS(rc)]
        q = {rc: c.qubit('d%d_%d' % rc) for rc in order}      # S data get local ids 0 .. R0*C0-1, row major
        b_anc = [c.qubit('ba%d' % k) for k in range(len(big_plaqs))]
        self.q = q
        self.s_local = [q[(r, cc)] for r in range(R0) for cc in range(C0)]   # index r*C0+cc = pass data index
        assert self.s_local == list(range(R0 * C0))
        t = 0
        c.op(t, 'R', self.s_local, noiseless=True)
        c.noiseless_tick(t)
        t = 1
        newR = [q[rc] for rc in sorted(big_data) if right(rc)]
        newZ = [q[rc] for rc in sorted(big_data) if below(rc)]
        if newR:
            c.op(t, 'RX', newR)
        if newZ:
            c.op(t, 'R', newZ)
        zcb = [(b_anc[k], [(kk + 1, q[(pl['i'] + a, pl['j'] + b)]) for kk, (a, b) in enumerate(O.ORDER_Z)
                           if (pl['i'] + a, pl['j'] + b) in big_data])
               for k, pl in enumerate(big_plaqs) if pl['type'] == 'Z']
        xcb = [(b_anc[k], [(kk + 1, q[(pl['i'] + a, pl['j'] + b)]) for kk, (a, b) in enumerate(O.ORDER_X)
                           if (pl['i'] + a, pl['j'] + b) in big_data], None)
               for k, pl in enumerate(big_plaqs) if pl['type'] == 'X']
        self.zplaq = [pl for pl in big_plaqs if pl['type'] == 'Z']
        self.xplaq = [pl for pl in big_plaqs if pl['type'] == 'X']
        zrecs, xrecs = [], []
        for rnd in range(self.rounds):
            zr, xr, t = O.emit_round(c, t + (1 if rnd == 0 else 0), zchecks=zcb, xchecks=xcb, nslots=4,
                                     x_links=False)
            zrecs.append(zr)
            xrecs.append(xr)
        allq = [q[rc] for rc in sorted(big_data)]
        c.op(t, 'M', allq, noiseless=True)          # liveness only; replaced by MPP in stim
        c.noiseless_tick(t)
        self.t_final = t
        # zero_noise: the same compiled ops (same noise model and SI1000 compilation), noise lines dropped in stim
        nm = NoiseModel(self.noise, self.p, merge_1q=(self.noise == 'SI1000'))
        self.write_meta = c.write(self.path, nm)
        self.zrec_idx = [[r.index for r in rr] for rr in zrecs]
        self.xrec_idx = [[r.index for r in rr] for rr in xrecs]
        self.nq_local = c.nq
        self.big_data = big_data
        self.inS, self.right, self.below = inS, right, below
        # S checks: (type, sorted S support) -> index in the pass's HZ / HX row order (surface_layout order)
        sz = [pl for pl in s_plaqs if pl['type'] == 'Z']
        sx = [pl for pl in s_plaqs if pl['type'] == 'X']
        self.sref = {}
        for a, pl in enumerate(sz):
            self.sref[('Z', tuple(sorted(tuple(x) for x in pl['supp'])))] = a
        for a, pl in enumerate(sx):
            self.sref[('X', tuple(sorted(tuple(x) for x in pl['supp'])))] = a

    # ------------------------------------------------------------------ stim
    def _to_stim(self):
        prep = stim.Circuit()
        body = stim.Circuit()
        tick = -1
        nrec = 0
        nrec_prep = 0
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
                    last_tick_ops.append((op, tg))       # the final noiseless M (dropped)
                    continue
                tgt.append(op, tg)
                if op in ('M', 'MX'):
                    if tick == 0:
                        nrec_prep += len(tg)
                    else:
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
        assert nrec_prep == 0
        assert len(last_tick_ops) == 1 and last_tick_ops[0][0] == 'M'
        # the compiled tick 0 must hold only the noiseless S reset
        assert len(prep) == 1 and prep[0].name == 'R', prep
        self.prep, self.body0 = prep, body
        self.nrec_body = nrec
        # record indices of the PIR are global (prep has none), so body record k = PIR record k
        self._detectors()

    def _detectors(self):
        D_ = self.D
        dets = []
        for sector, typ, plist, recs in (('X', 'Z', self.zplaq, self.zrec_idx), ('Z', 'X', self.xplaq, self.xrec_idx)):
            for rnd in range(self.rounds):
                for a, pl in enumerate(plist):
                    if rnd > 0:
                        dets.append(dict(sector=sector, kind='bulk', round=rnd, check=a,
                                         recs=[recs[rnd][a], recs[rnd - 1][a]], ref=None))
                        continue
                    supp = [tuple(x) for x in pl['supp']]
                    sp = sorted(x for x in supp if self.inS(x))
                    npart = [x for x in supp if not self.inS(x)]
                    okN = all((self.below(x) if typ == 'Z' else self.right(x)) for x in npart)
                    if not okN:
                        continue
                    if not sp:
                        dets.append(dict(sector=sector, kind='new', round=0, check=a, recs=[recs[0][a]], ref=None))
                        continue
                    key = (typ, tuple(sp))
                    if key in self.sref:
                        dets.append(dict(sector=sector, kind='old' if not npart else 'merged', round=0, check=a,
                                         recs=[recs[0][a]], ref=(typ, self.sref[key])))
            # final: noiseless MPP of every check of this type, compared with the last round
            for a, pl in enumerate(plist):
                dets.append(dict(sector=sector, kind='final', round=self.rounds, check=a,
                                 recs=[('mpp', typ, a), recs[self.rounds - 1][a]], ref=None))
        self.dets = dets
        # final MPP block (appended after the body): one MPP per check, Z checks first then X checks
        self.mpp_index = {}
        k = 0
        for typ, plist in (('Z', self.zplaq), ('X', self.xplaq)):
            for a, pl in enumerate(plist):
                self.mpp_index[(typ, a)] = k
                k += 1
        self.n_mpp = k
        self.zbar_big = [self.q[(r, self.c0)] for r in range(D_)]
        self.xbar_big = [self.q[(0, cc)] for cc in range(D_)]
        self.det_sector = np.array([d['sector'] for d in dets])
        self.det_ref = [d['ref'] for d in dets]

    def mpp_block(self, qmap=None, types=('Z', 'X')):
        """Noiseless MPP of every check (Z then X, in plaquette order).  Returns (circuit, {(typ, a): k})."""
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

    def sampling_circuit(self):
        """Body + final MPPs + detectors of both sectors (first-round references left out: absolute) + obs 0 (Zbar)
        and obs 1 (Xbar).  Local qubit ids.  Detector j of this circuit is self.dets[j]."""
        c = self.body0.copy()
        mpp, idx = self.mpp_block()
        nb = self.nrec_body
        c += mpp
        ntot = nb + len(idx)
        for d in self.dets:
            tg = []
            for r in d['recs']:
                k = (nb + idx[(r[1], r[2])]) if isinstance(r, tuple) else r
                tg.append(stim.target_rec(k - ntot))
            c.append('DETECTOR', tg)
        c.append('OBSERVABLE_INCLUDE', [stim.target_z(x) for x in self.zbar_big], 0)
        c.append('OBSERVABLE_INCLUDE', [stim.target_x(x) for x in self.xbar_big], 1)
        return c

    def standalone_circuit(self, sector):
        """Growth from a perfect S for one sector (decoding model of the escape check): S data reset noiselessly in
        |0> (sector X: X errors, Zbar) or |+> (sector Z), the body, the final MPPs of that type, the sector's
        detectors (first-round references absolute: the S checks of that type are deterministic 0) and obs 0."""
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
            d = self.dets[j]
            tg = []
            for r in d['recs']:
                k = (nb + idx[(r[1], r[2])]) if isinstance(r, tuple) else r
                tg.append(stim.target_rec(k - ntot))
            c.append('DETECTOR', tg)
        if sector == 'X':
            c.append('OBSERVABLE_INCLUDE', [stim.target_z(x) for x in self.zbar_big], 0)
        else:
            c.append('OBSERVABLE_INCLUDE', [stim.target_x(x) for x in self.xbar_big], 0)
        return c, sel

    def resources(self):
        """Qubit count and depth of the growth (ticks of the compiled circuit from the new-data resets to the last
        noisy measurement), and qubit-rounds."""
        wm = self.write_meta
        lc = wm['live_counts']
        ntick = wm['ntick']
        return dict(qubits=int(self.nq_local), data=self.D * self.D, ancillas=self.D * self.D - 1,
                    compiled_ticks=int(ntick - 2), rounds=self.rounds,
                    qubit_ticks=int(sum(x[0] for x in lc[1:ntick - 1])))
