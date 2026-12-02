"""pass72b copy of the review's brk.py (seeds from BRK_SEED0, default 1001; is_zanc added for brk_coef.py).

Reviewer's independent check of the bracketed control-flip class (pass72 REVIEW).

For a column qubit c (BRANCHQ r) we find, in each gate, the layer ops of c (CX between c and a copy, CC with control c),
the last noise location on c before them (X_b) and the first one after them (X_a, the noise of the last unfan CX when it
exists). We force X on c there, run the engine in trace mode (no sampled noise, every detector printed) over several
seeds and report: engine status and lambda, number of nonzero detectors, number of flipped records, and F of the
output from PSI_OUT and the final frame (no decoder correction).

    python brk.py <engine> <pir> <seeds> <r or all> [<r2>]
"""
import json
import os
import subprocess
import sys
import tempfile

import numpy as np

NOISE = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')
PAIR = ('QDEP2', 'TDEP2', 'HDEP2')
W = np.exp(2j * np.pi / 3)


def target_state():
    # |omega^2> in the basis {|+>_L, |->_L}, as post/decoders.py OMEGA2 (the noiseless run gives F=1 with it)
    v = np.array([1 + W ** 2, 1 - W ** 2]) / 2
    return v / np.linalg.norm(v)


class Pir:
    def __init__(self, path):
        self.path = path
        self.lines = open(path).read().split('\n')
        self.branchq = {}
        self.zbar = []
        self.xbar = []
        self.nqubits = 0
        self.qlocs = {}   # qubit -> list of (tick, op, line_ordinal, target_index, side)
        self.qops = {}    # qubit -> list of (tick, op, partner or None)
        self.orig = {}    # compiled tick -> original tick (the protocol's layer ticks are original ticks)
        self.tlocs = {}   # qutrit -> list of TDEP1 locations (tick, op, line_ordinal, target_index, 0)
        self.cct = {}     # qutrit -> ticks of CC gates that target it
        self.tmeas = []   # ticks of qutrit measurements (TM, TMX) in the main circuit
        nl = -1
        tick = -1
        blk = False
        for L in self.lines:
            s = L.split()
            if not s:
                continue
            op = s[0]
            if op == 'OFFLINE_BEGIN':
                blk = True
            elif op == 'OFFLINE_END':
                blk = False
            if op == 'BRANCHQ':
                self.branchq[int(s[1])] = int(s[2])
            elif op == 'ZBAR':
                self.zbar = [int(x) for x in s[1:]]
            elif op == 'XBAR':
                self.xbar = [int(x) for x in s[1:]]
            elif op == 'QUBITS':
                self.nqubits = int(s[1])
            elif op == 'TICK' and not blk:
                tick = int(L.split('#')[1].split()[0])
                self.orig[tick] = int(L.split('orig')[1].split()[0]) if 'orig' in L else tick
            if op in NOISE:
                nl += 1
                if blk:
                    continue
                tg = [int(x) for x in s[2:]]
                if op in ('QDEP2',):
                    for k in range(0, len(tg), 2):
                        for side in (0, 1):
                            self.qlocs.setdefault(tg[k + side], []).append((tick, op, nl, k // 2, side))
                elif op == 'HDEP2':
                    for k in range(0, len(tg), 2):
                        self.qlocs.setdefault(tg[k], []).append((tick, op, nl, k // 2, 0))
                elif op in ('QDEP1', 'QXERR', 'QZERR'):
                    for k, x in enumerate(tg):
                        self.qlocs.setdefault(x, []).append((tick, op, nl, k, 0))
                elif op == 'TDEP1':
                    for k, x in enumerate(tg):
                        self.tlocs.setdefault(x, []).append((tick, op, nl, k, 0))
                continue
            if blk:
                continue
            if op in ('CX', 'CZ'):
                tg = [int(x) for x in s[1:]]
                for k in range(0, len(tg), 2):
                    a, b = tg[k], tg[k + 1]
                    self.qops.setdefault(a, []).append((tick, 'CXc' if op == 'CX' else 'CZ', b))
                    self.qops.setdefault(b, []).append((tick, 'CXt' if op == 'CX' else 'CZ', a))
            elif op == 'H':
                for x in s[1:]:
                    self.qops.setdefault(int(x), []).append((tick, 'H', None))
            elif op == 'CC':
                tg = [int(x) for x in s[1:]]
                for k in range(0, len(tg), 3):
                    self.qops.setdefault(tg[k + 1], []).append((tick, 'CC', tg[k + 2]))
                    self.cct.setdefault(tg[k + 2], []).append(tick)
            elif op in ('TM', 'TMX'):
                self.tmeas.append(tick)
            elif op in ('M', 'MX', 'R', 'RX'):
                for x in s[1:]:
                    self.qops.setdefault(int(x), []).append((tick, op, None))
        stem = path[:-4]
        self.prot = json.load(open(stem + '.protocol.json'))
        meta = json.load(open(stem + '.meta.json'))
        self.qn = meta.get('qubit_names')

    def is_copy(self, q):
        if self.qn is None:
            return None
        n = self.qn[q]
        return n.startswith('p') and '_c' in n or n.startswith('cp') or 'copy' in n

    def is_zanc(self, q):
        """outer Z-check ancilla (the only interactions that see an X on a column qubit)"""
        return self.qn is not None and self.qn[q].startswith('o_z')

    def layer_span(self, c, gate, r):
        """ticks of the layer ops of column qubit c in gate `gate` (copies' CX and c's CC)."""
        Ls = [L for L in self.prot['layers'] if L['gate'] == gate and L['r'] == r]
        L = Ls[0]
        lo = min(L.get('tf', L['t0']), L['t0']) - 1
        hi = L['t1'] + 4
        tks = []
        for (t, kind, other) in self.qops.get(c, []):
            if not (lo <= self.orig.get(t, t) <= hi):
                continue
            if kind == 'CC':
                tks.append(t)
            elif kind in ('CXc', 'CXt', 'CZ') and other is not None and self.is_copy(other):
                tks.append(t)
        return min(tks), max(tks), L

    def bracket(self, r, gate):
        c = self.branchq[r]
        t0, t1, L = self.layer_span(c, gate, r)
        locs = sorted(self.qlocs[c])
        hs = [t for (t, k, o) in self.qops.get(c, []) if k == 'H']
        lastH = max([t for t in hs if t < t0], default=-1)      # noise at the H tick acts after the H
        firstH = min([t for t in hs if t > t1], default=10 ** 9)
        before = [x for x in locs if lastH <= x[0] < t0]
        tb = max(x[0] for x in before)
        xb = [x for x in before if x[0] == tb][-1]
        after = [x for x in locs if t1 <= x[0] < firstH]
        at = [x for x in after if x[0] == t1 and x[1] == 'QDEP2']
        xa = at[0] if at else min(after)
        between = [o for o in self.qops.get(c, []) if xb[0] < o[0] <= xa[0]]
        return dict(c=c, gate=gate, r=r, span=(t0, t1), Xb=xb, Xa=xa, ops_between=between)


def fline(loc, x=1, z=0):
    tick, op, nl, k, side = loc
    if op in ('QDEP2',):
        e = [0, 0, 0, 0]
        e[2 * side] = x
        e[2 * side + 1] = z
        return '%d %d %d %d %d %d' % (nl, k, *e)
    if op == 'HDEP2':
        return '%d %d %d %d 0 0' % (nl, k, x, z)
    return '%d %d %d %d' % (nl, k, x, z)


def run_trace(engine, pir, faults, seed, wd):
    ff = os.path.join(wd, 'f.txt')
    with open(ff, 'w') as fh:
        fh.write('\n'.join(faults) + '\n')
    out = os.path.join(wd, 't.txt')
    r = subprocess.run([engine, pir, 'trace', 'faults=' + ff, 'seed=%d' % seed, 'abort=0', 'out=' + out],
                       capture_output=True, text=True)
    if r.returncode:
        raise RuntimeError(r.stderr[-1500:])
    res = dict(ndet=0, nflip=0, status=None, lam=None, psi=None, fx=None, fz=None, rtdec=0, info_off=0)
    for L in open(out):
        s = L.split()
        if not s:
            continue
        if s[0] == 'DET':
            v = int(s[3].split('=')[1])
            if v != 0:
                res['ndet'] += 1
        elif s[0] == 'REC':
            f = [x for x in s if x.startswith('flip=')][0]
            if int(f.split('=')[1]) != 0:
                res['nflip'] += 1
        elif s[0] == 'STATUS':
            res['status'] = s[1]
            res['lam'] = int([x for x in s if x.startswith('lambda=')][0].split('=')[1])
        elif s[0] == 'FRAMEQ':
            res['fx'] = [int(ch) for ch in s[1].split('=')[1]]
            res['fz'] = [int(ch) for ch in s[2].split('=')[1]]
        elif s[0] == 'PSI_OUT':
            v = [float(x) for x in s[1:5]]
            res['psi'] = np.array([v[0] + 1j * v[1], v[2] + 1j * v[3]])
        elif s[0] == 'RTDEC':
            corr = L.split('correction=')[1].strip() if 'correction=' in L else ''
            if corr and corr not in ('-', '[]', ''):
                res['rtdec'] += 1
        elif s[0] == 'INFO' and 'offchannel' in L:
            res['info_off'] += 1
    return res


def fidelity(P, res):
    if res['psi'] is None:
        return None
    a = sum(res['fx'][q] for q in P.zbar) % 2
    b = sum(res['fz'][q] for q in P.xbar) % 2
    v = res['psi'].copy()
    if b:
        v = v[::-1]
    if a:
        v[1] *= -1
    n = np.sum(np.abs(v) ** 2)
    return float(np.abs(np.vdot(target_state(), v)) ** 2 / n)


def summarize(P, engine, name, faults, seeds, wd):
    rows = []
    for sd in seeds:
        res = run_trace(engine, P.path, faults, sd, wd)
        rows.append((res['status'], res['lam'], res['ndet'], res['nflip'], res['rtdec'],
                     None if res['psi'] is None else round(fidelity(P, res), 4), res['info_off']))
    agg = {}
    for x in rows:
        agg[x] = agg.get(x, 0) + 1
    print('  %-34s' % name, '; '.join('%s lam=%s dets=%d flips=%d rtcorr=%d F=%s off=%d: %d' % (k + (v,))
                                      for k, v in sorted(agg.items(), key=lambda kv: -kv[1])), flush=True)
    return rows


def main():
    engine, pir, nseed = sys.argv[1], sys.argv[2], int(sys.argv[3])
    which = sys.argv[4]
    r2 = int(sys.argv[5]) if len(sys.argv) > 5 else None
    P = Pir(pir)
    s0 = int(os.environ.get('BRK_SEED0', '1001'))
    seeds = list(range(s0, s0 + nseed))
    wd = tempfile.mkdtemp(prefix='brk_', dir=os.environ.get('BRK_TMP', None))
    rs = sorted(P.branchq) if which == 'all' else [int(which)]
    print('PIR', pir)
    for r in rs:
        b1, b2 = P.bracket(r, 0), P.bracket(r, 1)
        print('column r=%d qubit %d: gate-1 layer ticks %s, Xb %s, Xa %s | gate-2 layer ticks %s, Xb %s, Xa %s'
              % (r, b1['c'], b1['span'], b1['Xb'][:2], b1['Xa'][:2], b2['span'], b2['Xb'][:2], b2['Xa'][:2]))
        print('   ops on c between Xb and Xa, gate 1:', [(t, k, o, P.qn[o] if (o is not None and P.qn) else '')
                                                       for (t, k, o) in b1['ops_between']])
        print('   ops on c between Xb and Xa, gate 2:', [(t, k, o, P.qn[o] if (o is not None and P.qn) else '')
                                                       for (t, k, o) in b2['ops_between']])
        X1, X2, X3, X4 = (fline(b1['Xb']), fline(b1['Xa']), fline(b2['Xb']), fline(b2['Xa']))
        summarize(P, engine, 'none', [], seeds[:4], wd)
        summarize(P, engine, 'X1 X2 (gate-1 flip)', [X1, X2], seeds, wd)
        summarize(P, engine, 'X3 X4 (gate-2 flip)', [X3, X4], seeds, wd)
        summarize(P, engine, 'X2 X3 (X between the gates)', [X2, X3], seeds, wd)
        summarize(P, engine, 'X1 X4 (X across both layers)', [X1, X4], seeds, wd)
        summarize(P, engine, 'X1 X2 X3 X4 (both brackets)', [X1, X2, X3, X4], seeds, wd)
        summarize(P, engine, 'X1 X2 X3', [X1, X2, X3], seeds, wd)
        if r2 is not None:
            c2 = P.bracket(r2, 1)
            Y3, Y4 = fline(c2['Xb']), fline(c2['Xa'])
            summarize(P, engine, 'X1 X2 on r=%d, X3 X4 on r=%d' % (r, r2), [X1, X2, Y3, Y4], seeds, wd)


if __name__ == '__main__':
    main()
