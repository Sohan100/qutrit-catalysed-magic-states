"""BP-OSD forced class weights on the joint DEM of the pass (the cheap forced decoder of studies/BB/decoders/code/
casecontrol.py, gap: BP-OSD-CS10 on H with the observable rows appended), for all four classes of the two observables.

    python osd72.py <pir> <q> <dec.npz> <out.npz> [rows.npy]
writes rows, Wo (rows, 4) class weights in nats (inf when the OSD solution is not valid), cpu (s per row).
The first stage of the soft score uses gap_osd = min over the classes other than GARI's of Wo minus Wo of GARI's
class (score72.py).
"""
import os
import sys
import time

import numpy as np
import scipy.sparse as sp

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from mirror72 import JointMirror, dem_matrices  # noqa: E402


class OsdGap:
    def __init__(self, dem, osd_order=10, max_iter=200):
        from ldpc import BpOsdDecoder
        H, L, pri, bad = dem_matrices(dem)
        assert not bad
        self.Ha = sp.vstack([H, L]).tocsc().astype(np.uint8)
        self.Har = self.Ha.tocsr()
        self.llr = np.log((1 - pri) / pri)
        self.nd = H.shape[0]
        self.settings = dict(max_iter=max_iter, bp_method='minimum_sum', ms_scaling_factor=1.0, osd_method='osd_cs',
                             osd_order=osd_order, schedule='parallel')
        self.dec = BpOsdDecoder(self.Ha, error_channel=list(pri), **self.settings)

    def class_weights(self, syn):
        W = np.full(4, np.inf)
        for c in range(4):
            sa = np.concatenate([np.asarray(syn, dtype=np.uint8), [c & 1, (c >> 1) & 1]]).astype(np.uint8)
            e = np.asarray(self.dec.decode(sa), dtype=np.uint8)
            if np.array_equal((self.Har @ e.astype(np.int64)) % 2, sa):
                W[c] = float(e.astype(np.float64) @ self.llr)
        return W


def main():
    pir, q, decf, out = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4]
    z = np.load(decf)
    nd = int(z['nd'])
    rows = np.load(sys.argv[5]) if len(sys.argv) > 5 else np.arange(len(z['F']))
    M = JointMirror(pir, q)
    O = OsdGap(M.dem())
    syn = np.unpackbits(z['syn'], axis=1)[:, :nd]
    Wo = np.zeros((len(rows), 4))
    cpu = np.zeros(len(rows))
    t0 = time.time()
    for i, r in enumerate(rows):
        c0 = time.process_time()
        Wo[i] = O.class_weights(syn[r])
        cpu[i] = time.process_time() - c0
    np.savez(out, rows=rows, Wo=Wo, cpu=cpu, settings=str(O.settings), q=q)
    print('osd72: %d rows in %.0fs (%.3f s per row)' % (len(rows), time.time() - t0, cpu.mean() if len(rows) else 0))


if __name__ == '__main__':
    main()
