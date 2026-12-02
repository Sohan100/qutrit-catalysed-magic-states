"""Engine rows of pass72b and the surface design's catalyst acceptance rule tl2s (post/soft.py SoftAnalyzer with
policy 'tl2s', the rule of the LADDER and of the final surface boards).

A row is accepted by the catalyst when, as follows:
  1. no strict (PS) detector fired (catalyst preparation, SD6 copy flags, SI1000 copy flags measured at the end),
  2. no catalyst check deviates in two or more slots of its time series (post/softcat.py
     CatalystSeries.accept_matrix2; the final-check detectors of the X checks continue their series),
  3. the final catalyst readout has zero X-check syndrome (strict final check, no correction),
  4. lambda read from the raw final string is 1.
The outer-code detectors are not post-selected: they go to the decoder. The interface is pass72's accept72.Rows, so
the copied decoders and tests run unchanged: catok = rules 2 and 3, lam = rule 4, ps_fired = rule 1, plus
tl (rule 2 alone) and syn0 (rule 3 alone) for the census.

    R = Rows(pir)
    sh = R.load(jsonl_or_rows)     # dict: s, D (rows, ndet), fx, fz, psi, fin, lam, ok, nrows, ps_fired, catok, tl, syn0
"""
import json
import os
import sys

import numpy as np

PROTOSIM = '@QCAT_ROOT@/root/home/claude/work/protosim'
if PROTOSIM not in sys.path:
    sys.path.insert(0, PROTOSIM)
from post.soft import pir_det_tags  # noqa: E402
from post.softcat import CatalystSeries  # noqa: E402
from post.decoders import CatalystFinal  # noqa: E402


class Rows:
    def __init__(self, pir):
        self.pir = pir
        self.tags = pir_det_tags(pir)
        self.ndet = max(self.tags) + 1
        self.outer = json.load(open(pir[:-4] + '.outer.json'))
        self.nd = len(self.outer['data_ids'])
        self.ps = np.array([('PS' in self.tags[j]) for j in range(self.ndet)], dtype=bool)
        with open(pir) as fh:
            assert not any(l.startswith('QLINK_CATBLOCK') for l in fh), 'Steane catalyst: use pass72 accept72'
        self.cser = CatalystSeries(pir)
        wmeta = json.load(open(pir[:-4] + '.meta.json'))
        self.catfinal = CatalystFinal(wmeta['meta']['catalyst'])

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
            s[i] = d.get('s', i)
            nf[i] = d.get('nf', -1)
        fin = [d['fin'] for d in keep]
        return dict(s=s, D=D, fx=fx, fz=fz, psi=psi, fin=fin, nf=nf, st=[d['st'] for d in keep])

    def accept(self, sh):
        D = sh['D']
        S = D.shape[0]
        if S == 0:
            z = np.zeros(0, dtype=bool)
            sh.update(ok=z, catok=z, ps_fired=z, tl=z, syn0=z, lam=np.zeros(0, dtype=int))
            return sh
        tl = self.cser.accept_matrix2(D)
        lam, syn0 = self.catfinal.decode(sh['fin'], correct=False)
        lam = np.asarray(lam, dtype=int)
        syn0 = np.asarray(syn0, dtype=bool)
        ps_fired = D[:, self.ps].any(axis=1)
        catok = tl & syn0
        sh.update(catok=catok, tl=tl, syn0=syn0, lam=lam, ps_fired=ps_fired, ok=(lam == 1) & catok & ~ps_fired)
        return sh

    def load(self, src):
        rows = [json.loads(l) for l in open(src)] if isinstance(src, str) else list(src)
        sh = self.parse(rows)
        sh['nrows'] = len(rows)
        return self.accept(sh)
