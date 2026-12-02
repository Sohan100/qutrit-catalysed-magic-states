"""Forced-fault experiments on the pass (pass72b copy: tl2s acceptance through accept72, optional forced-gap score): run the engine on the zero-rate twin of a PIR (noise lines kept with rate 0,
so locations keep their indices) with a given fault list forced into every shot, then apply the catalyst rule and the
joint GARI decoder of the real-rate PIR.

    from force72 import Forcer
    Fo = Forcer(pir, q)
    Fo.noise_lines(op, tick, target_qudit)      # -> [(noise-line ordinal, position)] of noise lines acting on that qudit
    res = Fo.run([(line, pos, paulis), ...], shots=40, seed=1)   # dict of status counts, F of accepted rows

noise_lines returns noise-line ordinals (0-based, counting every noise line in file order), as the engine's fault
files expect (core/TRACE_FORMAT.md).
"""
import json
import os
import subprocess
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from accept72 import Rows  # noqa: E402
from mirror72 import JointMirror  # noqa: E402
from gari72 import GariJoint  # noqa: E402
from post.decoders import fidelity  # noqa: E402

ENGINE = '@QCAT_ROOT@/studies/R12R_rtcorr/engine/protosim_r12'
NOISE = ('QDEP1', 'QDEP2', 'QXERR', 'QZERR', 'TDEP1', 'TDEP2', 'TXERR', 'TZERR', 'HDEP2')
PAIR = ('QDEP2', 'TDEP2', 'HDEP2')


def zero_twin(src, dst):
    import glob
    import shutil
    out = []
    sdir = os.path.dirname(os.path.abspath(src))
    for L in open(src):
        t = L.split()
        if t and t[0] in ('CATALYST', 'OUTER') and not t[1].startswith('/'):
            t[1] = os.path.join(sdir, t[1])
            out.append(' '.join(t) + '\n')
            continue
        if t and t[0] in NOISE:
            t[1] = '0'
            out.append(' '.join(t) + '\n')
        else:
            out.append(L)
    open(dst, 'w').write(''.join(out))
    sd, dd = src[:-4], dst[:-4]
    for f in glob.glob(sd + '.*.json'):
        shutil.copy(f, dd + f[len(sd):])


class Forcer:
    def __init__(self, pir, q, workdir=None):
        self.pir = pir
        self.q = q
        self.wd = workdir or os.path.join(os.path.dirname(pir), '..', 'tmp', 'force')
        os.makedirs(self.wd, exist_ok=True)
        self.zpir = os.path.join(self.wd, os.path.basename(pir)[:-4] + '_zero.pir')
        if not os.path.exists(self.zpir):
            zero_twin(pir, self.zpir)
        self.lines = open(pir).read().split('\n')
        self.R = Rows(pir)
        self.M = JointMirror(pir, q)
        self.G = GariJoint(self.M.dem(), self.M.typ)
        # tick of every line (main ticks only)
        # noise-line ordinal of every PIR line (the engine's fault files count noise lines in file order,
        # offline blocks included)
        self.nl_of = []
        c = 0
        for L in self.lines:
            s0 = L.split()
            if s0 and s0[0] in NOISE:
                self.nl_of.append(c)
                c += 1
            else:
                self.nl_of.append(-1)
        self.tick_of = []
        t = -1
        blk = False
        for L in self.lines:
            s = L.split()
            if s and s[0] == 'OFFLINE_BEGIN':
                blk = True
            if s and s[0] == 'OFFLINE_END':
                blk = False
            if s and s[0] == 'TICK' and not blk:
                t = int(L.split('#')[1]) if '#' in L and L.split('#')[1].strip().isdigit() else t + 1
            self.tick_of.append(-1 if blk else t)

    def noise_lines(self, op, tick, qudit):
        out = []
        for i, L in enumerate(self.lines):
            s = L.split()
            if not s or s[0] != op or self.tick_of[i] != tick:
                continue
            tg = [int(x) for x in s[2:]]
            if op in PAIR:
                for k in range(0, len(tg), 2):
                    if qudit in (tg[k], tg[k + 1]):
                        out.append((self.nl_of[i], k // 2, tg[k], tg[k + 1]))
            else:
                for k, x in enumerate(tg):
                    if x == qudit:
                        out.append((self.nl_of[i], k))
        return out

    def cc_ticks(self, qutrit):
        """main ticks of the CC ops that target catalyst qutrit `qutrit`, with (branch bit, control qubit)."""
        out = []
        for i, L in enumerate(self.lines):
            s = L.split()
            if s and s[0] == 'CC':
                tg = [int(x) for x in s[1:]]
                for k in range(0, len(tg), 3):
                    if tg[k + 2] == qutrit:
                        out.append((self.tick_of[i], tg[k], tg[k + 1]))
        return out

    def gap(self, syn, pred):
        """pass72b: full Tesseract forced gap (dB) of decoded rows, as the production score (gap72.py)."""
        from tess72 import TessGap, forced_gap, DB
        if getattr(self, 'T', None) is None:
            self.T = TessGap(self.M.dem())
        chat = pred[:, 0].astype(int) + 2 * pred[:, 1].astype(int)
        out = []
        for i in range(len(chat)):
            W, low, cpu = self.T.class_weights(syn[i], chat=int(chat[i]), full=False)
            out.append(float(forced_gap(W[None], chat[i:i + 1], np.array([np.inf]))[0] * DB))
        return out

    def run(self, faults, shots=40, seed=1, tag='f', score=False):
        ff = os.path.join(self.wd, tag + '.faults')
        with open(ff, 'w') as fh:
            for f in faults:
                fh.write(' '.join(str(x) for x in f) + '\n')
        out = os.path.join(self.wd, tag + '.jsonl')
        r = subprocess.run([ENGINE, self.zpir, 'direct', 'shots=%d' % shots, 'seed=%d' % seed, 'abort=1',
                            'force=' + ff, 'out=' + out], capture_output=True, text=True)
        if r.returncode:
            raise RuntimeError('engine: ' + r.stderr[-2000:])
        rows = [json.loads(l) for l in open(out)]
        sh = self.R.load(rows)
        res = dict(shots=shots, rows=len(rows), ps=int(sh['ps_fired'].sum()),
                   catrule=int((~sh['catok'] & ~sh['ps_fired']).sum()),
                   lam=int(((sh['lam'] != 1) & sh['catok'] & ~sh['ps_fired']).sum()), ok=int(sh['ok'].sum()))
        idx = np.flatnonzero(sh['ok'])
        if len(idx):
            syn = self.M.syndromes(sh['D'][idx])
            a0, b0 = self.M.frame_obs(sh['fx'][idx], sh['fz'][idx])
            g = self.G.decode(syn)
            F = fidelity(sh['psi'][idx], a0 ^ g['pred'][:, 0], b0 ^ g['pred'][:, 1])
            Fraw = fidelity(sh['psi'][idx], a0, b0)
            res.update(F=[round(float(x), 4) for x in F], wrong=int((1 - F > 1e-6).sum()),
                       nev=[int(x) for x in syn.sum(axis=1)], Fpsi_only=[round(float(x), 3) for x in Fraw])
            if score == 'wrong':
                # forced gap of the wrong rows only (nan elsewhere)
                bad = np.flatnonzero(1 - F > 1e-6)
                gg = np.full(len(F), np.nan)
                if len(bad):
                    gg[bad] = self.gap(syn[bad], g['pred'][bad])
                res['gap_dB'] = [round(float(x), 1) for x in gg]
            elif score:
                res['gap_dB'] = [round(x, 1) for x in self.gap(syn, g['pred'])]
        os.remove(out)
        return res
