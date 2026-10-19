"""Memory-mapped .npy slice tables for post.slicedec.SliceDecoder (same as B_handoff2 jointdec.MSliceDecoder.tables):
import this module before building BBPass to share tables between processes and with the hand-off's re-decoder."""
import math, os, time
import numpy as np
import post.slicedec


def _tables(self, cache_path=None, verbose=True):
    self.S = []; self.M = []
    for r in range(self.R):
        n = self.nbits[r]
        size = (1 << n) * self.nlab
        fz = '%s.r%d.npz' % (cache_path, r)
        if os.path.exists(fz):                       # production cache (.npz, loaded in memory)
            z = np.load(fz)
            self.S.append(z['S']); self.M.append(z['M'])
            continue
        fS = '%s.r%d.S.npy' % (cache_path, r); fM = '%s.r%d.M.npy' % (cache_path, r)
        if not (os.path.exists(fS) and os.path.exists(fM)):
            S = np.zeros(size); M = np.full(size, np.float32(1e30), dtype=np.float32)
            S[0] = 1.0; M[0] = 0.0
            ar = np.arange(size, dtype=np.int64)
            for (j, fpv, lab) in self.single[r]:
                idx = (fpv * self.nlab) | lab
                perm = ar ^ idx
                odds = math.exp(self.lo[j])
                S = S + odds * S[perm]
                np.minimum(M, M[perm] + np.float32(self.w[j]), out=M)
            tag = '.tmp%d.npy' % os.getpid()
            np.save(fS + tag, S); np.save(fM + tag, M)
            os.replace(fS + tag, fS); os.replace(fM + tag, fM)
            del S, M
        self.S.append(np.load(fS, mmap_mode='r'))
        self.M.append(np.load(fM, mmap_mode='r'))


post.slicedec.SliceDecoder.tables = _tables
