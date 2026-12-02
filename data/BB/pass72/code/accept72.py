"""Engine rows of the pass and the catalyst acceptance rule of set 2a (post/softbb.py SoftBB.load, Steane branch).

A row is accepted by the catalyst when no strict (PS) detector fired (catalyst preparation, copy flags), the
qudit-level rule of post/softcat_q.py (QuditRule) accepts its Steane and final-check detectors, and lambda read
from the final string after the rule's weight-1 correction is 1.  The outer-code detectors are not post-selected:
they go to the decoder.

    R = Rows(pir)
    sh = R.load(jsonl_or_rows)     # dict: s, D (rows, ndet), fx, fz, psi, fin, lam, ok, nrows, ps_fired, catok
"""
import json
import os
import sys

import numpy as np

PROTOSIM = '@QCAT_ROOT@/root/home/claude/work/protosim'
if PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)
from post.soft import pir_det_tags  # noqa: E402
from post.softcat_q import QuditRule  # noqa: E402
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import mkpir  # noqa: E402
mkpir.patch_codes()     # qr_19_1_6 from code/codes/ (QuditRule reads H_Z through gadgets.catalyst)


class Rows:
    def __init__(self, pir):
        self.pir = pir
        self.tags = pir_det_tags(pir)
        self.ndet = max(self.tags) + 1
        self.outer = json.load(open(pir[:-4] + '.outer.json'))
        self.nd = len(self.outer['data_ids'])
        self.ps = np.array([('PS' in self.tags[j]) for j in range(self.ndet)], dtype=bool)
        self.qrule = QuditRule(pir)

    def parse(self, rows):
        keep = [d for d in rows if d.get('st') in ('accepted', 'completed') and 'fin' in d]
        S = len(keep)
        D = np.zeros((S, self.ndet), dtype=np.uint8)
        fx = np.zeros((S, self.nd), dtype=np.uint8)
        fz = np.zeros((S, self.nd), dtype=np.uint8)
        psi = np.zeros((S, 2), dtype=complex)
        s = np.zeros(S, dtype=np.int64)
        nf = np.zeros(S, dtype=np.int64)
        for i, d in enumerate(keep):
            D[i, d.get('det', [])] = 1
            fx[i] = np.frombuffer(d['fx'].encode(), dtype=np.uint8) - 48
            fz[i] = np.frombuffer(d['fz'].encode(), dtype=np.uint8) - 48
            p = d['psi']
            psi[i] = [p[0] + 1j * p[1], p[2] + 1j * p[3]]
            s[i] = d['s']
            nf[i] = d.get('nf', -1)
        fin = [d['fin'] for d in keep]
        return dict(s=s, D=D, fx=fx, fz=fz, psi=psi, fin=fin, nf=nf, st=[d['st'] for d in keep])

    def accept(self, sh):
        D = sh['D']
        S = D.shape[0]
        if S == 0:
            z = np.zeros(0, dtype=bool)
            sh.update(ok=z, catok=z, ps_fired=z, lam=np.zeros(0, dtype=int))
            return sh
        catok, M = self.qrule.accept(D, sh['fin'])
        lam = self.qrule.lam(M)
        ps_fired = D[:, self.ps].any(axis=1)
        sh.update(catok=catok, lam=lam, ps_fired=ps_fired, ok=(lam == 1) & catok & ~ps_fired)
        return sh

    def load(self, src):
        rows = [json.loads(l) for l in open(src)] if isinstance(src, str) else list(src)
        sh = self.parse(rows)
        sh['nrows'] = len(rows)
        return self.accept(sh)
